clear; close all; clc;
outdir = fullfile(fileparts(mfilename('fullpath')), 'figuras');
if ~exist(outdir, 'dir'), mkdir(outdir); end

base = mm_params();
seed = 2026;
cMR  = [0.00 0.45 0.74];
cZF  = [0.85 0.33 0.10];
fid  = fopen(fullfile(outdir, 'resultados.txt'), 'w');
tic;

rng(1);
Nu = 250; u = rand(Nu,1); v = rand(Nu,1);
r1 = sqrt(base.rmin^2 + u*(base.R^2 - base.rmin^2));
r2 = base.rmin + u*(base.R - base.rmin);
f = newfig([100 100 900 420]);
tl = tiledlayout(1,2,'TileSpacing','compact');
titles = {'Uniforme na área (correto)','Uniforme no raio (incorreto)'};
rr = {r1, r2};
for i = 1:2
    nexttile; hold on; axis equal; box on; grid on;
    th = linspace(0,2*pi,400);
    plot(base.R*cos(th), base.R*sin(th), 'k-');
    plot(base.rmin*cos(th), base.rmin*sin(th), 'k--');
    scatter(rr{i}.*cos(2*pi*v), rr{i}.*sin(2*pi*v), 12, cMR, 'filled');
    plot(0,0,'k^','MarkerFaceColor','k','MarkerSize',8);
    xlabel('x (m)'); ylabel('y (m)'); title(titles{i});
    xlim([-1.05 1.05]*base.R); ylim([-1.05 1.05]*base.R);
end
exportgraphics(f, fullfile(outdir,'fig0_geometria.png'), 'Resolution', 200);

Mv = [16 32 64 128 256];
A  = mm_sweep(base, 'M', Mv, seed);
fprintf(fid, '=== (A) Taxa media por usuario x M (K=%d) ===\n', base.K);
fprintf(fid, '%6s %8s %8s %8s %8s %9s %9s\n','M','LB_MR','ERG_MR','LB_ZF','ERG_ZF','gapMR%','gapZF%');
for i = 1:numel(Mv)
    fprintf(fid, '%6d %8.3f %8.3f %8.3f %8.3f %9.2f %9.2f\n', Mv(i), A.LB_MR(i), A.ERG_MR(i), ...
        A.LB_ZF(i), A.ERG_ZF(i), 100*(1-A.LB_MR(i)/A.ERG_MR(i)), 100*(1-A.LB_ZF(i)/A.ERG_ZF(i)));
end

f = newfig([100 100 640 460]);
plot_four(Mv, A, cMR, cZF); set(gca,'XScale','log','XTick',Mv);
xlabel('Número de antenas na BS, M'); ylabel('Taxa média por usuário (bit/s/Hz)');
title(sprintf('Taxa x M  (K = %d, \\rho_d\\beta_{borda} = %d dB)', base.K, base.snr_edge_dB));
exportgraphics(f, fullfile(outdir,'fig1_taxa_vs_M.png'), 'Resolution', 200);

f = newfig([100 100 640 460]); hold on; grid on; box on;
plot(Mv, 100*(1-A.LB_MR./A.ERG_MR), 'o-', 'Color', cMR, 'LineWidth', 1.8, 'MarkerFaceColor', cMR);
plot(Mv, 100*(1-A.LB_ZF./A.ERG_ZF), 's-', 'Color', cZF, 'LineWidth', 1.8, 'MarkerFaceColor', cZF);
set(gca,'XScale','log','XTick',Mv);
xlabel('Número de antenas na BS, M'); ylabel('(R^{erg} - R^{LB}) / R^{erg}  (%)');
title('Diferença relativa genie-aided x endurecimento');
legend('MR','ZF','Location','northeast');
exportgraphics(f, fullfile(outdir,'fig2_gap_vs_M.png'), 'Resolution', 200);

rng(3); Mh = [16 32 64 128 256 512]; Nh = 4000; cv = zeros(size(Mh));
for i = 1:numel(Mh)
    g = (randn(Mh(i),Nh) + 1i*randn(Mh(i),Nh))/sqrt(2);
    gain = sum(abs(g).^2,1)/Mh(i);
    cv(i) = std(gain)/mean(gain);
end
f = newfig([100 100 640 460]);
loglog(Mh, cv, 'o-', 'Color', cMR, 'LineWidth', 1.8, 'MarkerFaceColor', cMR); hold on;
loglog(Mh, 1./sqrt(Mh), 'k--', 'LineWidth', 1.2); grid on;
xlabel('Número de antenas na BS, M'); ylabel('desvio-padrão / média de ||g_k||^2/M');
legend('Simulado','1/\surd{M}','Location','northeast'); set(gca,'XTick',Mh);
title('Endurecimento de canal');
exportgraphics(f, fullfile(outdir,'fig3_endurecimento.png'), 'Resolution', 200);

R0 = mm_simulate(base, seed);
f = newfig([100 100 640 460]); hold on; grid on; box on;
cdfplot_(R0.LB_MR(:),  '-',  cMR); cdfplot_(R0.ERG_MR(:), '--', cMR);
cdfplot_(R0.LB_ZF(:),  '-',  cZF); cdfplot_(R0.ERG_ZF(:), '--', cZF);
xlabel('Taxa por usuário (bit/s/Hz)'); ylabel('CDF');
legend('MR - alcançável (LB)','MR - ergódica (genie)','ZF - alcançável (LB)','ZF - ergódica (genie)','Location','southeast');
title(sprintf('CDF das taxas por usuário  (M = %d, K = %d)', base.M, base.K));
exportgraphics(f, fullfile(outdir,'fig4_cdf_base.png'), 'Resolution', 200);
fprintf(fid, '\n=== Cenario-base (M=%d, K=%d): percentis da taxa por usuario ===\n', base.M, base.K);
for fn = {'LB_MR','ERG_MR','LB_ZF','ERG_ZF'}
    x = R0.(fn{1})(:);
    fprintf(fid, '%-7s  5%%: %6.3f   50%%: %6.3f   95%%: %6.3f   media: %6.3f\n', fn{1}, ...
        prctile(x,5), prctile(x,50), prctile(x,95), mean(x));
end
fprintf(fid, 'rho_d = %.1f dB, rho_u = %.1f dB, tau_d/tau_c = %.3f\n', 10*log10(R0.rho_d), 10*log10(R0.rho_u), R0.pre);
fprintf(fid, 'gamma/beta medio = %.4f\n', mean(R0.gamma(:)./R0.beta(:)));

Pv = [0 3 6 9 12 15 18 21 23];
B  = mm_sweep(base, 'Pu_dBm', Pv, seed);
fprintf(fid, '\n=== (B) x Pu (M=%d, K=%d): qualidade da estimacao e taxa media por usuario ===\n', base.M, base.K);
fprintf(fid, '%5s %7s %7s | %7s %7s %7s %7s | %7s %7s\n','Pu','g/b','g/b_5%','LB_MR','ERG_MR','LB_ZF','ERG_ZF','5%LB_MR','5%LB_ZF');
for i = 1:numel(Pv)
    fprintf(fid, '%5d %7.3f %7.3f | %7.3f %7.3f %7.3f %7.3f | %7.3f %7.3f\n', Pv(i), B.gb(i), B.gb5(i), ...
        B.LB_MR(i), B.ERG_MR(i), B.LB_ZF(i), B.ERG_ZF(i), B.p5.LB_MR(i), B.p5.LB_ZF(i));
end

f = newfig([100 100 640 460]);
plot_four(Pv, B, cMR, cZF);
xlabel('Potência de uplink P_u (dBm)'); ylabel('Taxa média por usuário (bit/s/Hz)');
title(sprintf('Taxa x P_u  (M = %d, K = %d, \\rho_d\\beta_{borda} = %d dB)', base.M, base.K, base.snr_edge_dB));
exportgraphics(f, fullfile(outdir,'fig5_taxa_vs_Pu.png'), 'Resolution', 200);

f = newfig([100 100 960 420]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile; hold on; grid on; box on;
plot(Pv, B.gb,  'k^-', 'LineWidth', 1.8, 'MarkerFaceColor', 'k');
plot(Pv, B.gb5, 'k^--', 'LineWidth', 1.8);
xlabel('P_u (dBm)'); ylabel('\gamma_k / \beta_k'); ylim([0 1]);
legend('média','percentil 5 %','Location','southeast');
title('Qualidade da estimação de canal');
nexttile; hold on; grid on; box on;
plot(Pv, B.p5.LB_MR, 'o-', 'Color', cMR, 'LineWidth', 1.8, 'MarkerFaceColor', cMR);
plot(Pv, B.p5.LB_ZF, 's-', 'Color', cZF, 'LineWidth', 1.8, 'MarkerFaceColor', cZF);
xlabel('P_u (dBm)'); ylabel('Taxa alcançável (bit/s/Hz)');
legend('MR','ZF','Location','southeast');
title('Usuários da borda (percentil 5 %)');
exportgraphics(f, fullfile(outdir,'fig6_estimacao_vs_Pu.png'), 'Resolution', 200);

Sv = -10:5:30;
C  = mm_sweep(base, 'snr_edge_dB', Sv, seed);
fprintf(fid, '\n=== (C) x SNR na borda (M=%d, K=%d): taxa media por usuario ===\n', base.M, base.K);
fprintf(fid, '%6s %8s %8s %8s %8s %8s\n','SNR','LB_MR','ERG_MR','LB_ZF','ERG_ZF','ZF/MR');
for i = 1:numel(Sv)
    fprintf(fid, '%6d %8.3f %8.3f %8.3f %8.3f %8.2f\n', Sv(i), C.LB_MR(i), C.ERG_MR(i), ...
        C.LB_ZF(i), C.ERG_ZF(i), C.LB_ZF(i)/C.LB_MR(i));
end

f = newfig([100 100 640 460]);
plot_four(Sv, C, cMR, cZF);
xlabel('\rho_d\beta_{borda} (dB)'); ylabel('Taxa média por usuário (bit/s/Hz)');
title(sprintf('Taxa x SNR na borda  (M = %d, K = %d)', base.M, base.K));
exportgraphics(f, fullfile(outdir,'fig7_taxa_vs_SNR.png'), 'Resolution', 200);

Mc = [32 100 256]; sty = {'o-','s-','^-'}; cc = lines(3);
f = newfig([100 100 640 460]); hold on; grid on; box on;
fprintf(fid, '\nRazao R_ZF/R_MR (taxa alcancavel) x SNR:\n%6s', 'SNR'); c = compose('M=%d', Mc); fprintf(fid, ' %8s', c{:}); fprintf(fid,'\n');
ratio = zeros(numel(Mc), numel(Sv));
for j = 1:numel(Mc)
    pj = base; pj.M = Mc(j);
    Cj = mm_sweep(pj, 'snr_edge_dB', Sv, seed);
    ratio(j,:) = Cj.LB_ZF ./ Cj.LB_MR;
    plot(Sv, ratio(j,:), sty{j}, 'Color', cc(j,:), 'LineWidth', 1.8, 'MarkerFaceColor', cc(j,:));
end
for i = 1:numel(Sv), fprintf(fid, '%6d', Sv(i)); fprintf(fid, ' %8.2f', ratio(:,i)); fprintf(fid, '\n'); end
yline(1, 'k--');
xlabel('\rho_d\beta_{borda} (dB)'); ylabel('R^{LB}_{ZF} / R^{LB}_{MR}');
legend(compose('M = %d', Mc), 'Location', 'northwest');
title(sprintf('Ganho do ZF sobre o MR  (K = %d)', base.K));
exportgraphics(f, fullfile(outdir,'fig8_ganhoZF_vs_SNR.png'), 'Resolution', 200);

Pc = [0 10 23]; cc = lines(3);
f = newfig([100 100 640 460]); hold on; grid on; box on;
fprintf(fid, '\nTaxa alcancavel (M=%d, K=%d) x SNR na borda, para varios Pu:\n%6s', base.M, base.K, 'SNR');
c = compose('MR@%ddBm', Pc); fprintf(fid, ' %10s', c{:}); c = compose('ZF@%ddBm', Pc); fprintf(fid, ' %10s', c{:}); fprintf(fid, '\n');
D = cell(1, numel(Pc));
for j = 1:numel(Pc)
    pj = base; pj.Pu_dBm = Pc(j);
    D{j} = mm_sweep(pj, 'snr_edge_dB', Sv, seed);
    plot(Sv, D{j}.LB_ZF, 's-',  'Color', cc(j,:), 'LineWidth', 1.8, 'MarkerFaceColor', cc(j,:));
    plot(Sv, D{j}.LB_MR, 'o--', 'Color', cc(j,:), 'LineWidth', 1.5);
end
for i = 1:numel(Sv)
    fprintf(fid, '%6d', Sv(i));
    for j = 1:numel(Pc), fprintf(fid, ' %10.3f', D{j}.LB_MR(i)); end
    for j = 1:numel(Pc), fprintf(fid, ' %10.3f', D{j}.LB_ZF(i)); end
    fprintf(fid, '\n');
end
lg = [compose('ZF, P_u = %d dBm', Pc); compose('MR, P_u = %d dBm', Pc)];
legend(lg(:), 'Location', 'northwest');
xlabel('\rho_d\beta_{borda} (dB)'); ylabel('Taxa alcançável média por usuário (bit/s/Hz)');
title(sprintf('Interação P_u x SNR de downlink  (M = %d, K = %d)', base.M, base.K));
exportgraphics(f, fullfile(outdir,'fig9_Pu_x_SNR.png'), 'Resolution', 200);

fprintf(fid, '\nTempo total: %.1f s\n', toc);
fclose(fid);
save(fullfile(outdir,'resultados.mat'), 'A', 'B', 'C', 'D', 'Mv', 'Pv', 'Sv', 'Pc', 'ratio', 'Mc', 'base');
type(fullfile(outdir,'resultados.txt'));

function plot_four(x, S, cMR, cZF)
hold on; grid on; box on;
plot(x, S.LB_MR,  'o-',  'Color', cMR, 'LineWidth', 1.8, 'MarkerFaceColor', cMR);
plot(x, S.ERG_MR, 'o--', 'Color', cMR, 'LineWidth', 1.8);
plot(x, S.LB_ZF,  's-',  'Color', cZF, 'LineWidth', 1.8, 'MarkerFaceColor', cZF);
plot(x, S.ERG_ZF, 's--', 'Color', cZF, 'LineWidth', 1.8);
legend('MR - alcançável (LB)','MR - ergódica (genie)','ZF - alcançável (LB)','ZF - ergódica (genie)', ...
    'Location','best');
end

function cdfplot_(x, ls, c)
x = sort(x(:)); y = (1:numel(x))'/numel(x);
plot(x, y, ls, 'Color', c, 'LineWidth', 1.8);
end

function f = newfig(pos)
f = figure('Position', pos, 'Color', 'w');
try, f.Theme = 'light'; catch, end
end

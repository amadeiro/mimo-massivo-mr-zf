function res = mm_simulate(p, seed)

if nargin < 2, seed = 1; end
rng(seed, 'twister');

M = p.M;  K = p.K;  Nd = p.Nd;  Nr = p.Nr;
assert(M > K, 'O ZF exige M > K.');

c0       = 3e8;
FSPL     = 20*log10(4*pi*1*p.fc/c0);
sigma2   = -174 + 10*log10(p.B) + p.NF;
rho_u    = 10^((p.Pu_dBm - sigma2)/10);
if p.useEdgeSNR
    PL_R  = FSPL + 10*p.n*log10(p.R);
    rho_d = 10^((p.snr_edge_dB + PL_R)/10);
else
    rho_d = 10^((p.Pd_dBm - sigma2)/10);
end

tau_p = K;
tau_d = p.tau_c - tau_p;
assert(tau_d > 0, 'tau_c deve ser maior que K.');
pre   = tau_d / p.tau_c;
eta   = ones(K,1)/K;
etaR  = reshape(eta, 1, K);

LB_MR  = zeros(K, Nd);  LB_ZF  = zeros(K, Nd);
ERG_MR = zeros(K, Nd);  ERG_ZF = zeros(K, Nd);
BETA   = zeros(K, Nd);  GAMMA  = zeros(K, Nd);

for d = 1:Nd
    u = rand(K,1);
    r = sqrt(p.rmin^2 + u*(p.R^2 - p.rmin^2));

    PL    = FSPL + 10*p.n*log10(r);
    beta  = 10.^((-PL + p.sigma_sh*randn(K,1))/10);
    gamma = tau_p*rho_u*beta.^2 ./ (1 + tau_p*rho_u*beta);
    BETA(:,d) = beta;  GAMMA(:,d) = gamma;

    sMR = M*rho_d*gamma.*eta ./ (1 + rho_d*beta*sum(eta));
    sZF = (M-K)*rho_d*gamma.*eta ./ (1 + rho_d*(beta-gamma)*sum(eta));
    LB_MR(:,d) = pre*log2(1 + sMR);
    LB_ZF(:,d) = pre*log2(1 + sZF);

    H1   = (randn(M,K,Nr) + 1i*randn(M,K,Nr))/sqrt(2);
    H2   = (randn(M,K,Nr) + 1i*randn(M,K,Nr))/sqrt(2);
    Ghat = H1 .* reshape(sqrt(gamma), 1, K);
    G    = Ghat + H2 .* reshape(sqrt(beta-gamma), 1, K);

    Gc   = conj(Ghat);
    A_MR = Gc ./ reshape(sqrt(M*gamma), 1, K);
    Gram = pagemtimes(Ghat, 'transpose', Gc, 'none');
    A_ZF = sqrt(M-K) * pagemtimes(Gc, pageinv(Gram)) .* reshape(sqrt(gamma), 1, K);

    ERG_MR(:,d) = pre*mean(log2(1 + inst_sinr(G, A_MR, rho_d, etaR)), 2);
    ERG_ZF(:,d) = pre*mean(log2(1 + inst_sinr(G, A_ZF, rho_d, etaR)), 2);
end

res.LB_MR = LB_MR;  res.LB_ZF = LB_ZF;
res.ERG_MR = ERG_MR; res.ERG_ZF = ERG_ZF;
res.beta = BETA; res.gamma = GAMMA;
res.rho_d = rho_d; res.rho_u = rho_u; res.pre = pre;
for f = {'LB_MR','LB_ZF','ERG_MR','ERG_ZF'}
    res.mean.(f{1}) = mean(res.(f{1}), 'all');
    res.sum.(f{1})  = mean(sum(res.(f{1}), 1));
end
end

function s = inst_sinr(G, A, rho_d, etaR)
E    = pagemtimes(G, 'transpose', A, 'none');
P    = rho_d * abs(E).^2 .* etaR;
K    = size(E,1);
sig  = reshape(P(repmat(logical(eye(K)), 1, 1, size(E,3))), K, []);
intf = squeeze(sum(P, 2)) - sig;
if K == 1, intf = intf(:).'; end
s    = sig ./ (1 + intf);
end

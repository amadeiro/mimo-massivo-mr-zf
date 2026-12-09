function out = mm_sweep(base, field, values, seed)
names = {'LB_MR','ERG_MR','LB_ZF','ERG_ZF'};
for n = names
    out.(n{1}) = zeros(size(values)); out.sum.(n{1}) = zeros(size(values)); out.p5.(n{1}) = zeros(size(values));
end
out.gb = zeros(size(values)); out.gb5 = zeros(size(values));
for i = 1:numel(values)
    p = base; p.(field) = values(i);
    r = mm_simulate(p, seed);
    for n = names
        out.(n{1})(i)     = r.mean.(n{1});
        out.sum.(n{1})(i) = r.sum.(n{1});
        out.p5.(n{1})(i)  = prctile(r.(n{1})(:), 5);
    end
    gb = r.gamma(:)./r.beta(:);
    out.gb(i) = mean(gb);  out.gb5(i) = prctile(gb, 5);
    fprintf('  %s = %g concluido\n', field, values(i));
end
end

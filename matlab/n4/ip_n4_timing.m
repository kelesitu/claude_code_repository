function T = ip_n4_timing(minsec)
%IP_N4_TIMING  Time the ip_n4_jobs calls: MATLAB's own function versus
%   ctrl_mex on packed operands (the converter's situation: no packing in
%   the loop). Also the cost of ctrl_pack itself for a few objects.
%
%   T = ip_n4_timing(minsec)   minsec: minimum time per measurement (0.3 s)
%
%   T(k): name, us_matlab, us_ctrl, speedup (microseconds per call)

if nargin < 1
    minsec = 0.3;
end
jobs = ip_n4_jobs();
T = struct('name', {}, 'us_matlab', {}, 'us_ctrl', {}, 'speedup', {});
for j = 1:numel(jobs)
    a = jobs(j).args;
    tc = per_call(@() ctrl_mex(a{:}), minsec);
    tm = NaN;
    if ~isempty(jobs(j).ml)
        try
            tm = per_call(jobs(j).ml, minsec);
        catch
            tm = NaN;      % MATLAB counterpart not available in this release
        end
    end
    T(end+1) = struct('name', jobs(j).name, 'us_matlab', 1e6 * tm, 'us_ctrl', 1e6 * tc, ...
        'speedup', tm / tc); %#ok<AGROW>
end
end

function t = per_call(fn, minsec)
fn();                            % warm-up (loads, JIT)
n = 1;
while true
    t0 = tic;
    for i = 1:n
        fn();
    end
    el = toc(t0);
    if el >= minsec || n >= 1e6
        t = el / n;
        return;
    end
    n = n * max(2, min(10, ceil(minsec / max(el, 1e-6))));
end
end

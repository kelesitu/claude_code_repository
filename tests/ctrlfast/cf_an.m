function r = cf_an(A, B, C, D, num, den, z, p, k, Ts, w, s, kind)
% analysis functions of one model: kind 1 ss, 2 tf, 3 zpk
switch kind
    case 1
        G = ss(A, B, C, D, Ts);
    case 2
        G = tf(num, den, Ts);
    otherwise
        G = zpk(z, p, k, Ts);
end
r = cell(1, 40);
i = 0;
i = i + 1; try, r{i} = freqresp(G, w); catch e, r{i} = e.identifier; end
i = i + 1; try, [h, ww] = freqresp(G, w(:)); r{i} = {h, ww}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = freqresp(G, w(1)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = evalfr(G, s); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = evalfr(G, real(s)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = pole(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = isstable(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = dcgain(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = norm(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = norm(G, 2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = norm(G, Inf); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = norm(G, inf, 1e-4); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = norm(G, 'inf'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = getPeakGain(G); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = getPeakGain(G, 1e-3); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = getPeakGain(G, [], [0.1 10]); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = allmargin(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = margin(G); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3, a4] = margin(G); r{i} = {a1, a2, a3, a4}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = margin(G); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = stepinfo(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = freqresp(G, []); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = norm(G, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = norm(G); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = stepinfo(G, 'SettlingTimeThreshold', 0.05); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = freqresp(G, w, 'Hz'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = evalfr(G, [s s]); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = freqresp(G, complex(w, 0)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = getPeakGain(G, 1e-3, [1 2 3]); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = pole(G, 1); catch e, r{i} = e.identifier; end
end

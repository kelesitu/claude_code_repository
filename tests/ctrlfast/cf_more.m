function r = cf_more(A, B, C, D, num, den, z, p, k, Ts, w, kind, nm)
% more forms; nm: 0 no names, 1 names on G, 2 names on both
switch kind
    case 1
        G = ss(A, B, C, D, Ts);
    case 2
        G = tf(num, den, Ts);
    otherwise
        G = zpk(z, p, k, Ts);
end
H = tf(num, den, Ts);
[ny, nu] = size(G);
if nm >= 1
    G.InputName = arrayfun(@(i) sprintf('u%d', i), (1:nu)', 'UniformOutput', false);
    G.OutputName = arrayfun(@(i) sprintf('y%d', i), (1:ny)', 'UniformOutput', false);
end
if nm >= 2
    H.InputName = 'u1';
    H.OutputName = 'e';
end
r = cell(1, 60);
i = 0;
i = i + 1; try, r{i} = size(G); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3] = size(G); r{i} = {a1, a2, a3}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {size(G, 1), size(G, 2), size(G, 3)}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {length(G), numel(G), ndims(G), isempty(G)}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G(1, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G(:, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G(1, :); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G([1 1], :); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G(end, end); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G(2, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G(true, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {G.Ts, G.ts}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {G.A, G.B, G.C, G.D, G.E, G.a}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {G.Numerator, G.Denominator, G.num, G.den}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {G.Z, G.P, G.K, G.k}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {G.InputName, G.OutputName, G.Name}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = sigma(G, w); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = sigma(G, w, 2); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = bandwidth(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = bandwidth(G, -6); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = getGainCrossover(G, 0.5); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = getGainCrossover(G, 0.5, 'all'); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zero(G); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = zero(G); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = tzero(G); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3] = damp(G); r{i} = {a1, a2, a3}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = damp(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = c2d(G, 0.05); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = c2d(G, 0.05, 'tustin'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = c2d(G, 0.05, 'Foh'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = c2d(G, 0.05, 'matched'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = d2c(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = d2c(G, 'tustin'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = minreal(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = minreal(G, 1e-3); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = step(G); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3] = step(G, 3); r{i} = {a1, a2, a3}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = step(G, 0:0.1:2); catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3, a4, a5] = ssdata(G); r{i} = {a1, a2, a3, a4, a5}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3] = tfdata(G); r{i} = {a1, a2, a3}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2] = tfdata(G, 'v'); r{i} = {a1, a2}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3, a4] = zpkdata(G); r{i} = {a1, a2, a3, a4}; catch e, r{i} = e.identifier; end
i = i + 1; try, [a1, a2, a3] = zpkdata(G, 'v'); r{i} = {a1, a2, a3}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = {order(G), isproper(G)}; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(G, H); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G * H; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = H * G; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G + H; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = series(H, G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = parallel(G, H); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = [G, H; H, G]; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = append(G, H, 2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = inv(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = -G; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G ^ 2; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = freqresp(G, w); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = stepinfo(G); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = [G; 2 * G]; catch e, r{i} = e.identifier; end
end

function r = cf_ops(A, B, C, D, num, den, z, p, k, Ts, M)
% operations on two models (ss, tf, zpk) and a matrix M
G1 = ss(A, B, C, D, Ts);
G2 = tf(num, den, Ts);
G3 = zpk(z, p, k, Ts);
r = cell(1, 40);
i = 0;
i = i + 1; try, r{i} = G1 + G2; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 - G3; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G1 * G2; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G3 * G1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 * G3; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(G1, G2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(G2, G3, +1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(G3, 2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(2, G2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = series(G1, G3); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = parallel(G2, G1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = [G1, G2]; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = [G2; G3; G1]; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = append(G1, G2, G3); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = blkdiag(G2, G3); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = -G1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = -G2; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = inv(G2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = inv(G3); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 ^ 2; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G3 ^ -1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G1 ^ 3; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = 2 * G1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 * 3; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G3 + 1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = M * G1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 * M; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = [G1, M]; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = [G3; 1]; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G1 ^ 1.5; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(G1, G2, 1, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G1 * ss(A, B, C, D); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 + tf(num, den); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = series(G2, G3) * feedback(G1, 1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G2 / G3; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = mtimes(G1, G2); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = plus(G2, 1.5); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = G1 - G1; catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = feedback(G1 * G2, G3); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = uminus(G3); catch e, r{i} = e.identifier; end
end

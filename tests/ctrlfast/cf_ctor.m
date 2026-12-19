function r = cf_ctor(A, B, C, D, num, den, z, p, k, Ts)
% constructors and conversions (fast forms and their neighbours)
r = cell(1, 24);
i = 0;
i = i + 1; try, r{i} = ss(A, B, C, D); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(A, B, C, D, Ts); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(A, B, C, 0); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(num, den); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(num, den, Ts); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zpk(z, p, k); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zpk(z, p, k, Ts); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(ss(A, B, C, D)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zpk(ss(A, B, C, D)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(tf(num, den)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zpk(tf(num, den)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(zpk(z, p, k)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(zpk(z, p, k)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(ss(A, B, C, D)); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(num, den, 'Ts', Ts); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(A, B, C, D, 'InputName', 'u'); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(num); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(D); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zpk([], p, k); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(1, den); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(A, B, C, D, -1); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = tf(num, [den(1:end-1) NaN]); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = ss(A, B, C, [D D]); catch e, r{i} = e.identifier; end
i = i + 1; try, r{i} = zpk(z, p, [k k]); catch e, r{i} = e.identifier; end
end

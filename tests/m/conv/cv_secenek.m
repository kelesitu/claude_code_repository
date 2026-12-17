function out = cv_secenek(n)
%CV_SECENEK  Converter test: optimget and odeget (names in any case,
%   empty and missing values, the default, structure arrays, empty
%   options).
o = optimset('TolX', 1e-3 * n, 'MaxIter', []);
e = odeset('RelTol', 1e-4, 'AbsTol', [1e-6; 1e-7], 'Refine', n);
out = {};
out{end + 1} = optimget(o, 'TolX', 5);
out{end + 1} = optimget(o, 'tolx', 5);
out{end + 1} = optimget(o, 'TOLX');
out{end + 1} = optimget(o, 'MaxIter', 200 * n);
out{end + 1} = size(optimget(o, 'MaxIter'));
out{end + 1} = optimget(o, 'MaxFunEvals', Inf);
out{end + 1} = optimget(o, 'Display', 'off');
out{end + 1} = odeget(e, 'RelTol', 1e-3);
out{end + 1} = odeget(e, 'abstol', 1e-6);
out{end + 1} = odeget(e, 'Refine', 4) + 1;
out{end + 1} = odeget(e, 'MaxStep', 0.1 * n);
out{end + 1} = size(odeget(e, 'InitialStep'));
out{end + 1} = odeget([], 'RelTol', 1e-3);
out{end + 1} = odeget(struct(), 'RelTol', 2);
out{end + 1} = optimget({}, 'TolX', 'x');
% structure arrays: the field read as o.(name) (an error); no element:
% the default
t = struct('TolX', {n, 3});
try
    out{end + 1} = optimget(t, 'tolx', 0);
catch
    out{end + 1} = 'dizi';
end
out{end + 1} = optimget(t([]), 'TolX', 9);
out{end + 1} = odeget(struct('RelTol', {}), 'RelTol', 8);
% in a loop with a computed name
nm = {'TolX', 'MaxIter', 'MaxFunEvals'};
acc = 0;
for k = 1:n
    acc = acc + optimget(o, nm{1 + mod(k, 3)}, k);
end
out{end + 1} = acc;
end

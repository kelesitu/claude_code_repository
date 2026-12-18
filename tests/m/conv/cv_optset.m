function out = cv_optset(n)
%CV_OPTSET  Converter test: optimset and odeset. Asks MATLAB its rules:
%   the field lists (with and without toolbox options), names in any case
%   and abbreviated, unknown and ambiguous names, structures before and
%   after names, structure fields in another case, empty arguments, value
%   checks, a function name as the only argument, errors; then the options
%   in fminsearch, fzero and ode45. Each call goes through opt_of: a
%   structure is given as its non-empty fields {name, value, ...}, an
%   error as its identifier.
w = n(1) / 5;
out = {};
% field lists
out{end + 1} = fieldnames(optimset())';
out{end + 1} = fieldnames(odeset())';
out{end + 1} = class(optimset());
out{end + 1} = size(odeset());
% optimset: names
out{end + 1} = opt_of(@() optimset('TolX', 1e-4 * w));
out{end + 1} = opt_of(@() optimset('tolx', 1e-4, 'MAXITER', 200, 'Display', 'off'));
out{end + 1} = opt_of(@() optimset('TolX', 1, 'TolX', 2 * w));
out{end + 1} = opt_of(@() optimset('maxfun', 100, 'maxi', 3));
out{end + 1} = opt_of(@() optimset('Tol', 1));
out{end + 1} = opt_of(@() optimset('MyOption', 3));
out{end + 1} = opt_of(@() optimset('TolX', 1, 'MyOption', 3));
out{end + 1} = opt_of(@() optimset('Algorithm', 'sqp'));
out{end + 1} = opt_of(@() optimset('TolCon', 1e-6, 'GradObj', 'on'));
out{end + 1} = opt_of(@() optimset('Jacobian', 'on'));
% optimset: structures
o1 = optimset('TolFun', 1e-6, 'MaxFunEvals', int32(400));
out{end + 1} = opt_of(@() o1);
out{end + 1} = opt_of(@() optimset(o1, 'TolX', 3));
out{end + 1} = opt_of(@() optimset('TolX', 3, o1));
out{end + 1} = opt_of(@() optimset(o1, optimset('Display', 'iter')));
s.tolfun = 5;
s.MaxIter = [];
s.display = 'final';
out{end + 1} = opt_of(@() optimset(s));
s2.Display = 'FINAL ';
s2.TolX = 2;
out{end + 1} = opt_of(@() optimset(s2));
t.Other = 1;
t.TolX = 9;
out{end + 1} = opt_of(@() optimset(t));
u(1).TolX = 1;
u(2).TolX = 2;
out{end + 1} = opt_of(@() optimset(u));
out{end + 1} = opt_of(@() optimset(struct('TolX', {})));
% optimset: empty arguments, values
out{end + 1} = opt_of(@() optimset([], 'TolX', 7));
out{end + 1} = opt_of(@() optimset([], 'TolX', 7, {}, zeros(0, 3)));
out{end + 1} = opt_of(@() optimset('TolX', 1, []));
out{end + 1} = opt_of(@() optimset('TolX', []));
out{end + 1} = opt_of(@() optimset('OutputFcn', @(x, v, st) false, 'PlotFcns', {}));
out{end + 1} = opt_of(@() optimset('FunValCheck', 'on', 'TolX', single(2)));
out{end + 1} = opt_of(@() optimset('Display', 'off  '));
out{end + 1} = opt_of(@() optimset('Display', 'OFF'));
out{end + 1} = opt_of(@() optimset('Display', 'loud'));
out{end + 1} = opt_of(@() optimset('TolX', -1));
out{end + 1} = opt_of(@() optimset('MaxIter', 'x'));
out{end + 1} = opt_of(@() optimset('TolX', [1, 2]));
out{end + 1} = opt_of(@() optimset('fminsearch'));
out{end + 1} = opt_of(@() optimset('fzero'));
% optimset: errors
out{end + 1} = opt_of(@() optimset('TolX'));
out{end + 1} = opt_of(@() optimset('TolX', 1, 'Display'));
out{end + 1} = opt_of(@() optimset(5, 1));
out{end + 1} = opt_of(@() optimset('', 1));
out{end + 1} = opt_of(@() optimset(['T'; 'o'], 1));
out{end + 1} = opt_of(@() optimset({'TolX'}, 1));
out{end + 1} = two_out(@optimset, 'TolX', 1);
c = {'TolX', 1e-3, 'MaxIter', 9};
out{end + 1} = opt_of(@() optimset(c{:}));
% optimset: use
out{end + 1} = fminsearch(@(v) (v - w) ^ 2, 1, optimset('TolX', 1e-8));
out{end + 1} = fzero(@(x) x ^ 3 - 2 * w, [0 3], optimset('TolX', 1e-12));
out{end + 1} = optimget(optimset('TolX', 4), 'tolx');
% odeset: names
out{end + 1} = opt_of(@() odeset('RelTol', 1e-6 * w, 'abstol', 1e-9));
out{end + 1} = opt_of(@() odeset('rel', 1e-4, 'ABST', 1e-8));
out{end + 1} = opt_of(@() odeset('Re', 1));
out{end + 1} = opt_of(@() odeset('mass', 1));
out{end + 1} = opt_of(@() odeset('M', 1));
out{end + 1} = opt_of(@() odeset('Foo', 1));
out{end + 1} = opt_of(@() odeset('RelTol', 1, 'Foo', 1));
% odeset: structures
o2 = odeset('RelTol', 1e-3, 'Events', @(t, y) deal(y(1), 1, 0));
out{end + 1} = opt_of(@() o2);
out{end + 1} = opt_of(@() odeset(o2, 'MaxStep', 0.1));
out{end + 1} = opt_of(@() odeset('MaxStep', 0.1, o2));
out{end + 1} = opt_of(@() odeset(odeset('RelTol', 1), odeset('AbsTol', 2)));
v.reltol = 2;
v.Stats = 'on';
v.Refine = [];
out{end + 1} = opt_of(@() odeset(v));
x.Foo = 1;
x.RelTol = 3;
out{end + 1} = opt_of(@() odeset(x));
out{end + 1} = opt_of(@() odeset(u));
out{end + 1} = opt_of(@() odeset(struct('RelTol', {})));
% odeset: empty arguments, errors
out{end + 1} = opt_of(@() odeset([], 'RelTol', 2));
out{end + 1} = opt_of(@() odeset('RelTol', 2, []));
out{end + 1} = opt_of(@() odeset('RelTol'));
out{end + 1} = opt_of(@() odeset('RelTol', 1, 'AbsTol'));
out{end + 1} = opt_of(@() odeset([], 1));
out{end + 1} = opt_of(@() odeset(5, 1));
out{end + 1} = opt_of(@() odeset({'RelTol'}, 1));
out{end + 1} = two_out(@odeset, 'RelTol', 1);
% odeset: use
[tt, yy] = ode45(@(t, y) -w * y, [0 1], 1, odeset('RelTol', 1e-8, 'AbsTol', 1e-10));
out{end + 1} = [tt(end), yy(end), numel(tt)];
out{end + 1} = odeget(odeset('Refine', 2), 'Refine', 7);
end

function z = opt_of(f)
% the non-empty fields of the structure f() returns, as {name, value, ...}
% (a function handle as 'fh'), or the identifier of the error it gives
try
    o = f();
catch err
    z = err.identifier;
    return
end
z = {};
c = fieldnames(o);
for k = 1:numel(c)
    v = o.(c{k});
    if ~isempty(v)
        if isa(v, 'function_handle')
            v = 'fh';
        end
        z{end + 1} = c{k}; %#ok<AGROW>
        z{end + 1} = v; %#ok<AGROW>
    end
end
end

function z = two_out(f, varargin)
try
    [p, q] = f(varargin{:}); %#ok<ASGLU>
    z = 'none';
catch err
    z = err.identifier;
end
end

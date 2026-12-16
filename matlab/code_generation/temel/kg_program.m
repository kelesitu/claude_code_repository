function o = kg_program(x, s) %#codegen
%KG_PROGRAM  Code-generation test: Programming > Function Basics and
%   input checks: nargin, nargout, varargin, varargout, narginchk,
%   nargoutchk, validateattributes (passing checks), pause, tic, toc.
%   x : double row vector (variable length, at least 2 elements, finite)
%   s : char row vector (variable length)

% --- variable inputs and outputs ---------------------------------------------
o.nin_1   = say_girdi(x);
o.nin_3   = say_girdi(x, s, 3);
[a, b, c] = cok_cikti(x);
o.vout_3  = [a, b, c];
[a, b] = cok_cikti(x);
o.vout_2  = [a, b];
o.vout_1  = cok_cikti(x);
o.nout_0  = cikti_say(x);
[p, q] = cikti_say(x);
o.nout_2  = [p, q];
o.vin_sum = topla(1, 2, x);
o.vin_0   = topla();
o.chk_in  = kontrol_girdi(x, 2);
[u, w] = kontrol_cikti(x);
o.chk_out = [u, w];
o.isnum_def = varsayilan(x);
o.isnum_two = varsayilan(x, 10);

% --- validateattributes, all passing ---------------------------------------
validateattributes(x, {'numeric'}, {'row', 'finite', 'nonempty', 'real'});
validateattributes(x, {'double', 'single'}, {'vector', 'numel', numel(x), 'ncols', numel(x), 'nrows', 1});
validateattributes(abs(x) + 1, {'numeric'}, {'positive', '>=', 1, '>', 0.5, 'nonzero', 'nonnan'});
validateattributes(-abs(x), {'numeric'}, {'<=', 0, '<', 1});
validateattributes(1:numel(x), {'numeric'}, {'increasing', 'nondecreasing', 'integer', 'positive'});
validateattributes(numel(x):-1:1, {'numeric'}, {'decreasing', 'nonincreasing'});
validateattributes(s, {'char'}, {'row', 'nonempty'}, 'kg_program', 's', 2);
validateattributes(x, {'numeric'}, {'size', [1 NaN], '2d', 'nonsparse'}, 'kg_program', 'x');
validateattributes(eye(3), {'double'}, {'square', 'diag', 'binary', 'nonnegative', 'ndims', 2}, 1);
validateattributes(2 * (1:3), {'numeric'}, {'even'});
validateattributes(2 * (1:3) + 1, {'numeric'}, {'odd'});
validateattributes(int8(3), {'int8', 'int16'}, {'scalar', 'positive', 'integer'});
validateattributes(single(2.5), {'single', 'double'}, {'scalar', 'positive'});
validateattributes(true, {'logical'}, {'scalar'});
validateattributes({}, {'cell'}, {});
validateattributes(x, {'double'}, {'vector'});
o.validated = true;
o.isobj = [isobject(x), isobject(s)];

% --- pause, tic, toc ---------------------------------------------------------
pause(0);
t0 = tic;
e = toc(t0);
o.toc_ok = e >= 0 && e < 60;
tic;
e = toc;
o.toc2_ok = e >= 0 && e < 60;
end

function n = say_girdi(varargin)
n = nargin;
end

function varargout = cok_cikti(x)
for k = 1:nargout
    varargout{k} = k * x(1);
end
if nargout == 0
    varargout{1} = -x(1);
end
end

function [a, b] = cikti_say(x)
a = nargout + x(1);
b = nargout;
end

function t = topla(varargin)
t = 0;
for k = 1:nargin
    t = t + sum(varargin{k});
end
end

function r = kontrol_girdi(x, k)
narginchk(1, 2);
r = x(k);
end

function [a, b] = kontrol_cikti(x)
nargoutchk(1, 2);
a = x(1);
b = x(end);
end

function r = varsayilan(x, k)
if nargin < 2
    k = 2;
end
r = x(1) * k;
end

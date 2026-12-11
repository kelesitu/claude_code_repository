function o = kg_dongu(n, v, s) %#codegen
%KG_DONGU  Code-generation test: Language Fundamentals > Loops and
%   Conditional Statements (for, while, break, continue, if/elseif/else,
%   switch, return, local functions, recursion).
%   n : nonnegative integer-valued double scalar
%   v : double row vector (variable length)
%   s : char row vector (variable length)

% --- for ----------------------------------------------------------------
acc = 0;
for k = 1:n
    acc = acc + k ^ 2;
end
o.for_sq     = acc;

down = zeros(1, 0);
coder.varsize('down');
for k = n:-2:1
    down = [down, k]; %#ok<AGROW>
end
o.for_down   = down;

frac = 0;
for t = 0:0.1:0.5                          % non-integer step
    frac = frac + t;
end
o.for_frac   = frac;

cnt_empty = 0;
for k = 5:1                                % never runs
    cnt_empty = cnt_empty + 1;
end
o.for_empty  = cnt_empty;

last_k = -1;
for k = 1:n
    last_k = k;
end
o.for_lastk  = last_k;                     % value after the loop

colsum = zeros(2, 1);
for c = [1 2 3; 4 5 6]                     % loops over the columns
    colsum = colsum + c;
end
o.for_cols   = colsum;

vsum = 0;
for e = [1.5 -2 4]                         % loops over the elements (constant
    vsum = vsum + e;                       % vector: Coder needs a known size)
end
for k = 1:numel(v)
    vsum = vsum + v(k);
end
o.for_vec    = vsum;

M = zeros(3, 4);
for i = 1:3
    for j = 1:4
        M(i, j) = 10 * i + j;
    end
end
o.for_nested = M;

% --- break / continue ---------------------------------------------------
firstNeg = 0;
for k = 1:numel(v)
    if v(k) < 0
        firstNeg = k;
        break
    end
end
o.brk_first  = firstNeg;

posSum = 0;
for k = 1:numel(v)
    if v(k) <= 0
        continue
    end
    posSum = posSum + v(k);
end
o.cont_sum   = posSum;

pairs = 0;
for i = 1:4
    for j = 1:4
        if j > i
            break                          % leaves only the inner loop
        end
        pairs = pairs + 1;
    end
end
o.brk_inner  = pairs;

% --- while --------------------------------------------------------------
x = n;
steps = 0;
while x ~= 1 && x > 0                      % Collatz steps
    if mod(x, 2) == 0
        x = x / 2;
    else
        x = 3 * x + 1;
    end
    steps = steps + 1;
end
o.while_coll = steps;

k = 0;
while true
    k = k + 1;
    if k ^ 2 > 50
        break
    end
end
o.while_true = k;

w = 0;
while w < 0                                % never runs
    w = w + 1;
end
o.while_none = w;

% --- if / elseif / else -------------------------------------------------
cls = zeros(1, numel(v));
for k = 1:numel(v)
    if isnan(v(k))
        cls(k) = -9;
    elseif v(k) < 0
        cls(k) = -1;
    elseif v(k) == 0
        cls(k) = 0;
    else
        cls(k) = 1;
    end
end
o.if_class   = cls;
o.if_empty   = ifValue(zeros(1, 0));       % if on empty -> false
o.if_matrix  = ifValue([1 2; 3 0]);        % if on matrix -> all nonzero
o.if_matrix2 = ifValue([1 2; 3 4]);
o.if_nan     = ifNotNan(NaN);

% --- switch -------------------------------------------------------------
o.sw_num     = [switchNum(1), switchNum(2), switchNum(3), switchNum(7), switchNum(-1)];
o.sw_str     = switchStr(s);
o.sw_strs    = [switchStr('elma'), switchStr('ARMUT'), switchStr('kiraz'), switchStr('xyz')];

% --- return, local functions, recursion ---------------------------------
o.ret_find   = firstAbove(v, 2);
o.ret_none   = firstAbove(v, 1e9);
o.rec_fact   = factRec(min(n, 10));
o.rec_gcd    = gcdRec(1071, 462);
[q, r]       = divmod(17, 5);
o.multi_out  = [q, r];
end

function y = ifValue(a)
if a
    y = 1;
else
    y = 0;
end
end

function y = ifNotNan(a)
y = 0;
if ~isnan(a)
    y = 1;
end
end

function y = switchNum(k)
switch k
    case 1
        y = 10;
    case {2, 3}
        y = 20;
    case 7
        y = 70;
    otherwise
        y = -1;
end
end

function y = switchStr(s)
switch lower(s)
    case 'elma'
        y = 1;
    case {'armut', 'ayva'}
        y = 2;
    case 'kiraz'
        y = 3;
    otherwise
        y = 0;
end
end

function idx = firstAbove(v, lim)
idx = 0;
for k = 1:numel(v)
    if v(k) > lim
        idx = k;
        return
    end
end
end

function f = factRec(k)
if k <= 1
    f = 1;
else
    f = k * factRec(k - 1);
end
end

function g = gcdRec(a, b)
if b == 0
    g = a;
else
    g = gcdRec(b, mod(a, b));
end
end

function [q, r] = divmod(a, b)
q = floor(a / b);
r = a - q * b;
end

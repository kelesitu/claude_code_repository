function r = cv_kapanis(n)
%CV_KAPANIS  Converter test: closures over loop variables, handles in
%   cells, functions returning functions.
fs = cell(1, n);
for k = 1:n
    fs{k} = @(x) x + k;
end
r = zeros(1, n);
for k = 1:n
    r(k) = fs{k}(10);
end
add = @(a) @(b) a + b;
add3 = add(3);
r(end + 1) = add3(4);
h = @sin;
r(end + 1) = h(0);
s.f = @(x) 2 * x;
r(end + 1) = s.f(5);
g = @(varargin) nargin_say(varargin{:});
r(end + 1) = g(1, 2, 3);
r(end + 1) = feval(add3, 1);
end

function n = nargin_say(varargin)
n = nargin;
end

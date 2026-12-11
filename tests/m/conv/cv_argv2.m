function r = cv_argv2(a, b)
%CV_ARGV2  Converter test: calls with several outputs, optional inputs.
if nargin < 2
    b = 10;
end
[p, q, s] = cv_argv(a, b, 3);
r = [p, q, s, cv_argv(1), nargin];
[~, w] = cv_argv(7);
r(end + 1) = w;
[mx, ix] = max([3 9 2]);
r = [r, mx, ix];
end

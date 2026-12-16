function [f1, f2] = freqspace(n, flag)
%FREQSPACE  Frequency spacing for frequency responses (mrt library; same
%   operations as MATLAB): f = freqspace(N), f = freqspace(N, 'whole'),
%   [f1, f2] = freqspace(N | [m n]), [x, y] = freqspace(..., 'meshgrid').
if nargin < 2
    flag = '';
end
if numel(n) == 1
    n = [n n];
end
if nargout > 1 || strcmp(flag, 'meshgrid')
    f1 = ((0:n(2) - 1) - floor(n(2) / 2)) * (2 / n(2));
    f2 = ((0:n(1) - 1) - floor(n(1) / 2)) * (2 / n(1));
    if strcmp(flag, 'meshgrid')
        [f1, f2] = meshgrid(f1, f2);
    end
elseif strcmp(flag, 'whole')
    f1 = (0:n(1) - 1) * (2 / n(1));
else
    f1 = (0:2 / n(1):1);
end
end

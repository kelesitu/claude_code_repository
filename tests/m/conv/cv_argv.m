function varargout = cv_argv(varargin)
%CV_ARGV  Converter test: varargin, varargout, nargin, nargout.
n = nargin;
for k = 1:nargout
    varargout{k} = k * n + numel(varargin);
end
if nargout == 0
    varargout{1} = -n;
end
end

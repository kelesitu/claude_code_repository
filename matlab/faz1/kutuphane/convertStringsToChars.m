function varargout = convertStringsToChars(varargin)
%CONVERTSTRINGSTOCHARS  Inputs returned unchanged (mrt library: there is no
%   string class, so no input needs converting).
if nargout > nargin
    error('MATLAB:TooManyOutputs', 'Too many output arguments.');
end
varargout = varargin(1:max(nargout, 1));
end

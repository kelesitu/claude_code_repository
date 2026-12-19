function [R, varargout] = ctrl_call(op, varargin)
%CTRL_CALL  Run a Control System Toolbox operation with the ctrl C library
%   and return the result as a MATLAB object.
%
%   R = ctrl_call(op, args...)
%   [R1, R2, ...] = ctrl_call(op, args...)   (operations with several outputs)
%
%   Example:
%     G = tf(1, [1 3 2]);  K = tunableGain('K', 1, 1);  K.Gain.Value = 2;
%     G.InputName = 'u';  G.OutputName = 'y';
%     K.InputName = 'e';  K.OutputName = 'u';
%     S = sumblk('e = r - y');
%     T = ctrl_call('connect', G, K, S, 'r', 'y');   % genss, as connect
%     [wc, k] = ctrl_call('getGainCrossover', [G 2*G; G G], 0.1, 'all');  % ctrl ext.
%
%   See ctrl_eval for the supported operations. Names other than those set
%   by connect are not propagated (that is the converter's job).

opx = op;
if nargout > 1
    opx = sprintf('%s:%d', op, nargout);
end
[Rs, reg, info] = ctrl_eval(opx, varargin{:});
R = ctrl_unpack(Rs, reg);
if nargout > 1
    if numel(info.out) < nargout - 1
        error('ctrl:unsupported', '%s: %d outputs supported', op, numel(info.out) + 1);
    end
    for k = 1:nargout - 1
        varargout{k} = ctrl_unpack(info.out{k}, reg); %#ok<AGROW>
    end
end
if strcmp(op, 'prescale') && isa(R, 'ss')
    R.Scaled = true;            % as MATLAB's prescale
end
% names set by connect, sumblk, getDelayModel or the constructor's
% name/value pairs (each only when given: ss(..., 'InputName', 'u'))
if ~isempty(info.InputName)
    R.InputName = info.InputName;
end
if ~isempty(info.OutputName)
    R.OutputName = info.OutputName;
end
end

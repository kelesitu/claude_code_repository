function R = ctrl_call(op, varargin)
%CTRL_CALL  Run a Control System Toolbox operation with the ctrl C library
%   and return the result as a MATLAB object.
%
%   R = ctrl_call(op, args...)
%
%   Example:
%     G = tf(1, [1 3 2]);  K = tunableGain('K', 1, 1);  K.Gain.Value = 2;
%     G.InputName = 'u';  G.OutputName = 'y';
%     K.InputName = 'e';  K.OutputName = 'u';
%     S = sumblk('e = r - y');
%     T = ctrl_call('connect', G, K, S, 'r', 'y');   % genss, as connect
%
%   See ctrl_eval for the supported operations. Names other than those set
%   by connect are not propagated (that is the converter's job).

[Rs, reg, info] = ctrl_eval(op, varargin{:});
R = ctrl_unpack(Rs, reg);
if strcmp(op, 'prescale') && isa(R, 'ss')
    R.Scaled = true;            % as MATLAB's prescale
end
if ~isempty(info.InputName)
    R.InputName = info.InputName;
    R.OutputName = info.OutputName;
end
end

function out = fftw(info, varargin)
%FFTW  FFTW planner settings (mrt library): the planner is always
%   'estimate' and there is no wisdom; settings are accepted and ignored.
info = lower(info);
switch info
    case 'planner'
        out = 'estimate';
    case {'dwisdom', 'swisdom', 'wisdom'}
        out = '';
    otherwise
        error('MATLAB:fftw:UnknownInfo', 'Unknown INFO argument.');
end
end

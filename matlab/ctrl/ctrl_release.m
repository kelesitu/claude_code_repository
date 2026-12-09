function r = ctrl_release(set)
%CTRL_RELEASE  MATLAB release whose definitions the ctrl results follow.
%
%   r = ctrl_release()        release of the running MATLAB as a number:
%                             year + 0 (a) or 0.5 (b), e.g. 2019.5 = R2019b
%   ctrl_release('R2021b')    follow another release from now on (in this
%   ctrl_release(2021.5)      MATLAB session or parfor worker)
%   ctrl_release([])          back to the running release
%
%   Inputs are accepted in every form any release since R2019b accepts
%   (e.g. 'RiseTimeLimits' and 'RiseTimeThreshold', stepDataOptions and
%   RespConfig). Outputs follow the release: where MATLAB changed a
%   result between releases (stepinfo R2021b: TransientTime and the
%   settling definitions; diskmargin R2020a: WorstPerturbation; damp
%   R2023b: poles at 0 and Inf), the result is that of release r.
%   Releases before R2019b count as R2019b.

persistent cur
if nargin == 1
    if isempty(set)
        cur = [];
    elseif ischar(set) || (isstring(set) && isscalar(set))
        cur = parse_release(char(set));
    else
        cur = double(set);
    end
end
if isempty(cur)
    r = running();
else
    r = cur;
end
end

function r = running()
persistent run
if isempty(run)
    run = 2019.5;
    try
        run = max(run, parse_release(version('-release')));
    catch
        % not MATLAB (Octave): the oldest supported release
    end
end
r = run;
end

function r = parse_release(s)
s = upper(strtrim(s));
if ~isempty(s) && s(1) == 'R'
    s = s(2:end);
end
if numel(s) ~= 5 || ~all(isstrprop(s(1:4), 'digit')) || ~any(s(5) == 'AB')
    error('ctrl:arg', 'ctrl_release: a release such as ''R2021b'' is expected');
end
r = str2double(s(1:4)) + 0.5 * (s(5) == 'B');
end

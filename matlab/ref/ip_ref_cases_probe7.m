function cases = ip_ref_cases_probe7()
%IP_REF_CASES_PROBE7  Round-18 probe: how c2d with 'tustin' / 'matched'
%   rounds a half-sample IODelay of a MIMO tf whose delays need internal
%   delays in ss.
%
%   probe6: every half-sample tie rounded up (also IODelay 0.05 at Ts =
%   0.1 in 2x2 models), except the entry (2,1) = 0.05 of
%   IODelay [0 0.2; 0.05 0.3], which rounded down. These cases vary that
%   matrix one entry at a time, compare with the ss route, and record the
%   ss realization MATLAB uses. Fixed textbook models only.
L = {};
L = ip_ref_section(L, 'probe7/tie', @sec_tie);
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_tie()
M2 = tf({1, [1 2]; 3, 1}, {[1 1], [1 3 2]; [1 4], [2 1]});
D = {
    'base',      [0 0.2; 0.05 0.3]
    'no22',      [0 0.2; 0.05 0]
    'no12',      [0 0; 0.05 0.3]
    'only21',    [0 0; 0.05 0]
    'swap',      [0.05 0.3; 0 0.2]
    't22_035',   [0 0.2; 0.05 0.35]
    't12_025',   [0 0.25; 0.05 0.3]
    'add11',     [0.1 0.2; 0.05 0.3]
    'r21_015',   [0 0.2; 0.15 0.3]
    'r21_025',   [0 0.2; 0.25 0.3]};
L = {};
for i = 1:size(D, 1)
    x = M2;
    x.IODelay = D{i, 2};
    id = ['probe7/tie/' D{i, 1}];
    L{end+1} = ip_ref_eval([id '/tustin'], 'c2d', {x, 0.1, 'tustin'}); %#ok<*AGROW>
    L{end+1} = ip_ref_eval([id '/ss'], 'ss', {x});
    L{end+1} = ip_ref_eval([id '/ss_tustin'], 'c2d', {ss(x), 0.1, 'tustin'});
    if i == 1
        L{end+1} = ip_ref_eval([id '/matched11'], 'c2d', {x(2, 1), 0.1, 'matched'});
        L{end+1} = ip_ref_eval([id '/tustin_row2'], 'c2d', {x(2, :), 0.1, 'tustin'});
        L{end+1} = ip_ref_eval([id '/tustin_col1'], 'c2d', {x(:, 1), 0.1, 'tustin'});
    end
end
end

function [tout, yout] = ipcl_ode23(odeFcn, tspan, y0, options)
%IPCL_ODE23  Bogacki-Shampine (2,3) pair as in MATLAB ode23 (mrt library).
%   Supports RelTol, AbsTol, MaxStep, InitialStep, Refine.
%   ode23 is a C builtin of mrt (mrt_ode.c) with the same steps; it runs
%   this file for the inputs it does not take (not real double, ...).
if nargin < 4
    options = [];
end
tspan = tspan(:);
ntspan = numel(tspan);
if ntspan < 2
    error('MATLAB:odearguments:SizeTspan', ...
        'The vector tspan must have at least 2 elements.');
end
t0 = tspan(1);
tfinal = tspan(end);
tdir = sign(tfinal - t0);
if t0 == tfinal
    error('MATLAB:odearguments:TspanEndpointsNotDistinct', ...
        'The last entry in tspan must be different from the first entry.');
end
y0 = y0(:);
neq = numel(y0);
f0 = feval(odeFcn, t0, y0);
f0 = f0(:);
rtol = odeget(options, 'RelTol', 1e-3);
if rtol < 100 * eps
    rtol = 100 * eps;
    warning('MATLAB:odearguments:RelTolIncrease', ...
        'RelTol has been increased to %g.', rtol);
end
atol = odeget(options, 'AbsTol', 1e-6);
threshold = atol(:) / rtol;
hmax = odeget(options, 'MaxStep', 0.1 * abs(tfinal - t0));
htry = abs(odeget(options, 'InitialStep', []));
htspan = abs(tspan(2) - tspan(1));
refine = max(1, odeget(options, 'Refine', 1));
if ntspan > 2
    outputAt = 1;
elseif refine <= 1
    outputAt = 2;
else
    outputAt = 3;
    S = (1:refine - 1) / refine;
end
t = t0;
y = y0;
tout = t;
yout = y;
next = 2;
pow = 1 / 3;
A = [1/2, 3/4, 1];
B = [
    1/2         0               2/9
    0           3/4             1/3
    0           0               4/9
    0           0               0
    ];
E = [-5/72; 1/12; 1/9; -1/8];
f = zeros(neq, 4);
hmin = 16 * eps(t);
if isempty(htry)
    absh = min(hmax, htspan);
    rh = norm(f0 ./ max(abs(y), threshold), inf) / (0.8 * rtol ^ pow);
    if absh * rh > 1
        absh = 1 / rh;
    end
    absh = max(absh, hmin);
else
    absh = min(hmax, max(hmin, htry));
end
f(:, 1) = f0;
done = false;
while ~done
    hmin = 16 * eps(t);
    absh = min(hmax, max(hmin, absh));
    h = tdir * absh;
    if 1.1 * absh >= abs(tfinal - t)
        h = tfinal - t;
        absh = abs(h);
        done = true;
    end
    nofailed = true;
    while true
        hA = h * A;
        hB = h * B;
        f(:, 2) = o23_col(feval(odeFcn, t + hA(1), y + f * hB(:, 1)));
        f(:, 3) = o23_col(feval(odeFcn, t + hA(2), y + f * hB(:, 2)));
        tnew = t + hA(3);
        if done
            tnew = tfinal;
        end
        h = tnew - t;
        ynew = y + f * hB(:, 3);
        f(:, 4) = o23_col(feval(odeFcn, tnew, ynew));
        err = absh * norm((f * E) ./ max(max(abs(y), abs(ynew)), threshold), inf);
        if err > rtol
            if absh <= hmin
                warning('MATLAB:ode23:IntegrationTolNotMet', ...
                    'Failure at t=%e.  Unable to meet integration tolerances without reducing the step size below the smallest value allowed (%e) at time t.', t, hmin);
                tout = tout(:);
                yout = yout.';
                return
            end
            if nofailed
                nofailed = false;
                absh = max(hmin, absh * max(0.5, 0.8 * (rtol / err) ^ pow));
            else
                absh = max(hmin, 0.5 * absh);
            end
            h = tdir * absh;
            done = false;
        else
            break
        end
    end
    if outputAt == 2
        tout = [tout, tnew]; %#ok<AGROW>
        yout = [yout, ynew]; %#ok<AGROW>
    elseif outputAt == 3
        tref = t + (tnew - t) * S;
        tout = [tout, tref, tnew]; %#ok<AGROW>
        yout = [yout, o23_ntrp(tref, t, y, h, f), ynew]; %#ok<AGROW>
    else
        while next <= ntspan
            if tdir * (tnew - tspan(next)) < 0
                break
            end
            tout = [tout, tspan(next)]; %#ok<AGROW>
            if tspan(next) == tnew
                yout = [yout, ynew]; %#ok<AGROW>
            else
                yout = [yout, o23_ntrp(tspan(next), t, y, h, f)]; %#ok<AGROW>
            end
            next = next + 1;
        end
    end
    if done
        break
    end
    if nofailed
        temp = 1.25 * (err / rtol) ^ pow;
        if temp > 0.2
            absh = absh / temp;
        else
            absh = 5.0 * absh;
        end
    end
    t = tnew;
    y = ynew;
    f(:, 1) = f(:, 4);
end
tout = tout(:);
yout = yout.';
end

function c = o23_col(v)
c = v(:);
end

function yinterp = o23_ntrp(tinterp, t, y, h, f)
BI = [
    1       -4/3        5/9
    0       1          -2/3
    0       4/3        -8/9
    0       -1          1
    ];
s = (tinterp - t) / h;
s = reshape(s, 1, []);
yinterp = repmat(y, 1, numel(s)) + f * (h * BI) * cumprod([s; s; s]);
end

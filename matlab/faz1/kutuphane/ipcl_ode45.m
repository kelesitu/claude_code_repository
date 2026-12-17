function [tout, yout] = ipcl_ode45(odeFcn, tspan, y0, options)
%IPCL_ODE45  Dormand-Prince (4,5) pair as in MATLAB ode45 (mrt library).
%   Supports RelTol, AbsTol, MaxStep, InitialStep, Refine.
%   ode45 is a C builtin of mrt (mrt_ode.c) with the same steps; it runs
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
refine = max(1, odeget(options, 'Refine', 4));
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
pow = 1 / 5;
a2 = 1/5;
a3 = 3/10;
a4 = 4/5;
a5 = 8/9;
b11 = 1/5;
b21 = 3/40;
b31 = 44/45;
b41 = 19372/6561;
b51 = 9017/3168;
b61 = 35/384;
b22 = 9/40;
b32 = -56/15;
b42 = -25360/2187;
b52 = -355/33;
b33 = 32/9;
b43 = 64448/6561;
b53 = 46732/5247;
b63 = 500/1113;
b44 = -212/729;
b54 = 49/176;
b64 = 125/192;
b55 = -5103/18656;
b65 = -2187/6784;
b66 = 11/84;
e1 = 71/57600;
e3 = -71/16695;
e4 = 71/1920;
e5 = -17253/339200;
e6 = 22/525;
e7 = -1/40;
f = zeros(neq, 7);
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
        f1 = f(:, 1);
        f2 = o45_col(feval(odeFcn, t + h .* a2, y + h .* (b11 .* f1)));
        f3 = o45_col(feval(odeFcn, t + h .* a3, y + h .* (b21 .* f1 + b22 .* f2)));
        f4 = o45_col(feval(odeFcn, t + h .* a4, ...
            y + h .* (b31 .* f1 + b32 .* f2 + b33 .* f3)));
        f5 = o45_col(feval(odeFcn, t + h .* a5, ...
            y + h .* (b41 .* f1 + b42 .* f2 + b43 .* f3 + b44 .* f4)));
        f6 = o45_col(feval(odeFcn, t + h, ...
            y + h .* (b51 .* f1 + b52 .* f2 + b53 .* f3 + b54 .* f4 + b55 .* f5)));
        tnew = t + h;
        if done
            tnew = tfinal;
        end
        h = tnew - t;
        ynew = y + h .* (b61 .* f1 + b63 .* f3 + b64 .* f4 + b65 .* f5 + b66 .* f6);
        f7 = o45_col(feval(odeFcn, tnew, ynew));
        f(:, 2) = f2;
        f(:, 3) = f3;
        f(:, 4) = f4;
        f(:, 5) = f5;
        f(:, 6) = f6;
        f(:, 7) = f7;
        fE = f1 * e1 + f3 * e3 + f4 * e4 + f5 * e5 + f6 * e6 + f7 * e7;
        err = absh * norm(fE ./ max(max(abs(y), abs(ynew)), threshold), inf);
        if err > rtol
            if absh <= hmin
                warning('MATLAB:ode45:IntegrationTolNotMet', ...
                    'Failure at t=%e.  Unable to meet integration tolerances without reducing the step size below the smallest value allowed (%e) at time t.', t, hmin);
                tout = tout(:);
                yout = yout.';
                return
            end
            if nofailed
                nofailed = false;
                absh = max(hmin, absh * max(0.1, 0.8 * (rtol / err) ^ pow));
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
        yint = o45_ntrp(tref, t, y, h, f);
        tout = [tout, tref, tnew]; %#ok<AGROW>
        yout = [yout, yint, ynew]; %#ok<AGROW>
    else
        while next <= ntspan
            if tdir * (tnew - tspan(next)) < 0
                break
            end
            tout = [tout, tspan(next)]; %#ok<AGROW>
            if tspan(next) == tnew
                yout = [yout, ynew]; %#ok<AGROW>
            else
                yout = [yout, o45_ntrp(tspan(next), t, y, h, f)]; %#ok<AGROW>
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
    f(:, 1) = f(:, 7);
end
tout = tout(:);
yout = yout.';
end

function c = o45_col(v)
c = v(:);
end

function yinterp = o45_ntrp(tinterp, t, y, h, f)
bi12 = -183/64;    bi13 = 37/12;    bi14 = -145/128;
bi32 = 1500/371;   bi33 = -1000/159; bi34 = 1000/371;
bi42 = -125/32;    bi43 = 125/12;    bi44 = -375/64;
bi52 = 9477/3392;  bi53 = -729/106;  bi54 = 25515/6784;
bi62 = -11/7;      bi63 = 11/3;      bi64 = -55/28;
bi72 = 3/2;        bi73 = -4;        bi74 = 5/2;
s = (tinterp - t) / h;
yinterp = zeros(size(y, 1), numel(tinterp));
for jj = 1:numel(tinterp)
    sj = s(jj);
    sj2 = sj .* sj;
    bs1 = (sj + sj2 .* (bi12 + sj .* (bi13 + bi14 * sj)));
    bs3 = (sj2 .* (bi32 + sj .* (bi33 + bi34 * sj)));
    bs4 = (sj2 .* (bi42 + sj .* (bi43 + bi44 * sj)));
    bs5 = (sj2 .* (bi52 + sj .* (bi53 + bi54 * sj)));
    bs6 = (sj2 .* (bi62 + sj .* (bi63 + bi64 * sj)));
    bs7 = (sj2 .* (bi72 + sj .* (bi73 + bi74 * sj)));
    yinterp(:, jj) = y + h * (f(:, 1) .* bs1 + f(:, 3) .* bs3 + ...
        f(:, 4) .* bs4 + f(:, 5) .* bs5 + f(:, 6) .* bs6 + f(:, 7) .* bs7);
end
end

function [q, errbnd] = ipcl_quadgk(FUN, a, b, varargin)
%IPCL_QUADGK  Adaptive Gauss-Kronrod (7,15) quadrature as in MATLAB quadgk
%   (mrt library). Real limits; options RelTol, AbsTol,
%   MaxIntervalCount, Waypoints.
%   quadgk is a C builtin of mrt (mrt_quadgk.c) with the same steps; it
%   runs this file for the inputs it does not take (limits, options or
%   waypoints that are not real double, NaN limits, waypoints that are
%   not finite or map to complex points) and, from the start, when FUN
%   gives a value that is not a real double row of its argument's size.
rtol = 1e-6;
atol = 1e-10;
maxIntervalCount = 650;
waypoints = [];
k = 1;
while k <= numel(varargin)
    nm = varargin{k};
    if k == numel(varargin)
        error('MATLAB:quadgk:invalidParamValuePair', ...
            'Parameter name-value pairs must be specified in pairs.');
    end
    val = varargin{k + 1};
    if strcmpi(nm, 'RelTol')
        rtol = val;
    elseif strcmpi(nm, 'AbsTol')
        atol = val;
    elseif strcmpi(nm, 'MaxIntervalCount')
        maxIntervalCount = val;
    elseif strcmpi(nm, 'Waypoints')
        waypoints = val;
    else
        error('MATLAB:quadgk:unknownOption', 'Unrecognized option ''%s''.', nm);
    end
    k = k + 2;
end
pnodes = [0.2077849550078985; 0.4058451513773972; 0.5860872354676911; ...
    0.7415311855993944; 0.8648644233597691; 0.9491079123427585; ...
    0.9914553711208126];
pwt = [0.2044329400752989, 0.1903505780647854, 0.1690047266392679, ...
    0.1406532597155259, 0.1047900103222502, 0.06309209262997855, ...
    0.02293532201052922];
pwt7 = [0, 0.1294849661688697, 0, 0.2797053914892767, 0, ...
    0.3818300505051189, 0, 0.4179591836734694];
NODES = [-pnodes(end:-1:1); 0; pnodes];
WT = [pwt(end:-1:1), 0.2094821410847278, pwt];
EWT = WT - [pwt7, pwt7(end - 1:-1:1)];
A = a;
B = b;
wp = reshape(waypoints, 1, []);
interval = [A, wp, B];
if isfinite(A) && isfinite(B)
    ptype = 1;
    if isempty(wp)
        tinterval = [-1, 1];
    else
        tinterval = 2 * sin(asin((A + B - 2 * interval) / (A - B)) / 3);
        tinterval(1) = -1;
        tinterval(end) = 1;
    end
elseif isfinite(A) && isinf(B)
    ptype = 2;
    s = sqrt(interval - A);
    tinterval = s ./ (1 + s);
    tinterval(1) = 0;
    tinterval(end) = 1;
elseif isinf(A) && isfinite(B)
    ptype = 3;
    s = -sqrt(B - interval);
    tinterval = s ./ (1 - s);
    tinterval(1) = -1;
    tinterval(end) = 0;
else
    ptype = 4;
    tinterval = 2 * interval ./ (1 + sqrt(1 + 4 * interval .^ 2));
    tinterval(1) = -1;
    tinterval(end) = 1;
end
if B < A && ptype == 1
    % the [a,b] -> [-1,1] map already carries the sign
end
if A == B
    q = 0;
    errbnd = 0;
    return
end
firsteval = true;
[tinterval, pathlen] = qgk_split(tinterval, 10);
q = 0;
errbnd = 0;
if pathlen == 0
    return
end
subs = [tinterval(1:end - 1); tinterval(2:end)];
q_ok = 0;
err_ok = 0;
while true
    midpt = sum(subs) / 2;
    halfh = diff(subs) / 2;
    x = NODES * halfh + midpt;
    x = reshape(x, 1, []);
    % map to the original variable
    if ptype == 1
        tt = 0.25 * (B - A) * x .* (3 - x .^ 2) + 0.5 * (B + A);
    elseif ptype == 2
        u = x ./ (1 - x);
        tt = A + u .^ 2;
    elseif ptype == 3
        u = x ./ (1 + x);
        tt = B - u .^ 2;
    else
        tt = x ./ (1 - x .^ 2);
    end
    if ~firsteval
        ax = abs(tt);
        if any(abs(diff(tt)) <= 100 * eps * max(ax(1:end - 1), ax(2:end)))
            warning('MATLAB:quadgk:MinStepSize', ...
                'Minimum step size reached; singularity possible.');
            break
        end
    end
    firsteval = false;
    y = feval(FUN, tt);
    if ptype == 1
        fx = 0.75 * (B - A) * y .* (1 - x .^ 2);
    elseif ptype == 2
        fx = 2 * u .* y ./ (1 - x) .^ 2;
    elseif ptype == 3
        fx = -2 * u .* y ./ (1 + x) .^ 2;
    else
        fx = y .* (1 + x .^ 2) ./ (1 - x .^ 2) .^ 2;
    end
    fx = reshape(fx, numel(WT), []);
    qsubs = (WT * fx) .* halfh;
    errsubs = (EWT * fx) .* halfh;
    q = sum(qsubs) + q_ok;
    tol = max(atol, rtol * abs(q));
    ndx = find(abs(errsubs) <= (2 * tol / pathlen) * abs(halfh));
    err_ok = err_ok + sum(errsubs(ndx));
    subs(:, ndx) = [];
    errsubs(ndx) = [];
    q_ok = q_ok + sum(qsubs(ndx));
    errbnd = abs(err_ok) + sum(abs(errsubs));
    if ~(isfinite(q) && isfinite(errbnd))
        warning('MATLAB:quadgk:NonFiniteValue', ...
            'Infinite or Not-a-Number value encountered.');
        break
    end
    if isempty(subs) || errbnd <= tol
        break
    end
    nsubs = 2 * size(subs, 2);
    if nsubs > maxIntervalCount
        warning('MATLAB:quadgk:MaxIntervalCountReached', ...
            'Reached the limit on the maximum number of intervals in use.');
        break
    end
    midpt(ndx) = [];
    subs = reshape([subs(1, :); midpt; midpt; subs(2, :)], 2, []);
end
end

function [x, pathlen] = qgk_split(x, minsubs)
absdx = abs(diff(x));
pathlen = x(end) - x(1);
if pathlen > 0
    udelta = minsubs / pathlen;
    nnew = ceil(absdx * udelta) - 1;
    idxnew = find(nnew > 0);
    nnew = nnew(idxnew);
    for j = numel(idxnew):-1:1
        k = idxnew(j);
        nnj = nnew(j);
        newpts = x(k) + (1:nnj) ./ (nnj + 1) * (x(k + 1) - x(k));
        x = [x(1:k), newpts, x(k + 1:end)];
    end
end
x(abs(diff(x)) == 0) = [];
if isscalar(x)
    x = [x(1), x(1)];
end
end

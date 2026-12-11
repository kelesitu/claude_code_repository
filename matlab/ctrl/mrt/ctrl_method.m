function varargout = ctrl_method(op, varargin)
%CTRL_METHOD  (mrt) a Control function, or a function called with a
%   model object argument: [y1, y2, ...] = op(args...).
%
%   Runs ctrl_call (the Control layer of matlab/ctrl) and gives the result
%   the I/O names MATLAB gives it (measured in ref_names.mat):
%     sys1 * sys2, series      inputs of the right / first, outputs of the
%                              left / second operand
%     +, -, parallel           names that agree (or are set on one side
%                              only), else ''
%     [sys1, sys2]             inputs side by side, outputs as for +
%     [sys1; sys2]             outputs stacked, inputs as for +
%     append, blkdiag          both side by side
%     feedback, conversions, minreal, c2d, ...   those of the first model
%     inv                      inputs and outputs swapped
%     sys(i, j)                the selected channels
%     lft                      the remaining channels of both models
%   connect and constructors set their own (ctrl_call). Also get, set,
%   properties / fieldnames of models.
%
%   Part of the Control glue (mrt_ctrlglue.c). The runtime calls it for
%   every builtin called with a model argument and for the Control
%   functions (mrt_ctrlfns.h).

n = max(1, nargout);
switch op
    case 'get'
        varargout{1} = get_props(varargin{:});
        return;
    case 'set'
        if nargout == 0
            error('ctrl:unsupported', 'set(sys, ...) needs an output: sys = set(sys, ...)');
        end
        x = varargin{1};
        for i = 2:2:numel(varargin) - 1
            x = ctrl_oset(x, varargin{i}, varargin{i + 1});
        end
        varargout{1} = x;
        return;
    case {'properties', 'fieldnames'}
        varargout{1} = ctrl_props(class(varargin{1}));
        return;
    case {'size', 'ndims', 'numel', 'length', 'isempty'}
        if strcmp(class(varargin{1}), 'frd')
            varargout = frd_size(op, n, varargin);
            return;
        end
    case 'eig'
        op = 'pole';
    case 'transpose'
        op = 'transpose';
end
outs = cell(1, n);
[outs{:}] = ctrl_call(op, varargin{:});
R = outs{1};
if isobject(R) && ctrl_ismodel(R) && ~any(strcmp(op, {'connect', 'getDelayModel', 'sumblk', ...
        'tunableGain', 'AnalysisPoint', 'ultidyn', 'getBlockValue'}))
    outs{1} = io_names(op, R, varargin);
elseif strcmp(op, 'loopsens') && isstruct(R) && ~isempty(varargin)
    outs{1} = loopsens_names(R, varargin{1});
end
varargout = outs;
end

% ---- loopsens: the signal names of MATLAB's loop (ref_robust.mat) ------
function S = loopsens_names(S, P)
[ny, nu] = dims_of(P);
du = vec_names('du', nu);
u = vec_names('u', nu);
uC = vec_names('uC', nu);
dy = vec_names('dy', ny);
y = vec_names('y', ny);
yP = vec_names('yP', ny);
f = {'Si', du, u; 'Ti', du, uC; 'So', dy, y; 'To', dy, yP; 'PSi', du, yP; 'CSo', dy, uC};
for i = 1:size(f, 1)
    if isfield(S, f{i, 1}) && isobject(S.(f{i, 1}))
        S.(f{i, 1}) = set_names(S.(f{i, 1}), f{i, 2}, f{i, 3});
    end
end
end

function c = vec_names(name, n)
if n == 1
    c = {name};
else
    c = arrayfun(@(i) sprintf('%s(%d)', name, i), (1:n).', 'UniformOutput', false);
end
end

function R = set_names(R, in, out)
% names stored in the properties struct (only those MATLAB would show)
[p, m] = ctrl_odata(R);
[ny, nu] = ctrl_dims(p);
if numel(in) == nu
    m.InputName = in(:);
end
if numel(out) == ny
    m.OutputName = out(:);
end
R = ctrl_onew(class(R), p, m);
end

% ---- frd (results of mussv and the like): size queries ------------------
function outs = frd_size(op, n, a)
p = ctrl_odata(a{1});
sz = [size(p.resp, 1), size(p.resp, 2)];
switch op
    case 'size'
        if numel(a) >= 2
            d = a{2};
            v = ones(size(d));
            v(d <= 2) = sz(d(d <= 2));
            outs = {v};
        elseif n == 1
            outs = {sz};
        else
            v = [sz, ones(1, n - 2)];
            outs = num2cell(v(1:n));
        end
    case 'ndims'
        outs = {2};
    case 'numel'
        outs = {1};
    case 'length'
        outs = {max(sz) * double(all(sz > 0))};
    otherwise
        outs = {any(sz == 0)};
end
end

% ---- get --------------------------------------------------------------
function v = get_props(x, name)
if nargin == 2
    v = ctrl_oget(x, name);
    return;
end
v = struct();
names = ctrl_props(class(x));
for i = 1:numel(names)
    v.(names{i}) = ctrl_oget(x, names{i});
end
end

% ---- I/O names ----------------------------------------------------------
function R = io_names(op, R, a)
[p, m] = ctrl_odata(R);
[ny, nu] = ctrl_dims(p);
in = [];
out = [];
mods = cellfun(@(x) isobject(x) && ctrl_ismodel(x), a);
switch op
    case {'plus', 'minus'}
        if numel(a) == 2
            in = merge(inn(a{1}, nu), inn(a{2}, nu));
            out = merge(outn(a{1}, ny), outn(a{2}, ny));
        end
    case 'parallel'
        if numel(a) == 2
            in = merge(inn(a{1}, nu), inn(a{2}, nu));
            out = merge(outn(a{1}, ny), outn(a{2}, ny));
        end
    case 'mtimes'
        if numel(a) == 2
            in = inn(a{2}, nu);
            out = outn(a{1}, ny);
        end
    case 'series'
        if numel(a) == 2
            in = inn(a{1}, nu);
            out = outn(a{2}, ny);
        end
    case 'horzcat'
        in = cat_names(a, 'in');
        out = outn(a{1}, ny);
        for i = 2:numel(a)
            out = merge(out, outn(a{i}, ny));
        end
    case 'vertcat'
        out = cat_names(a, 'out');
        in = inn(a{1}, nu);
        for i = 2:numel(a)
            in = merge(in, inn(a{i}, nu));
        end
    case {'append', 'blkdiag'}
        in = cat_names(a, 'in');
        out = cat_names(a, 'out');
    case 'inv'
        in = outn(a{1}, nu);
        out = inn(a{1}, ny);
    case 'mrdivide'
        % sys1 / sys2 = sys1 * inv(sys2)
        in = outn(a{2}, nu);
        out = outn(a{1}, ny);
    case 'mldivide'
        % sys1 \ sys2 = inv(sys1) * sys2
        in = inn(a{2}, nu);
        out = inn(a{1}, ny);
    case 'index'
        if numel(a) >= 3
            out = outn(a{1}, -1);
            in = inn(a{1}, -1);
            out = out(sel(a{2}, out));
            in = in(sel(a{3}, in));
        end
    case 'lft'
        if numel(a) >= 2
            [ny1, nu1] = dims_of(a{1});
            [ny2, nu2] = dims_of(a{2});
            if numel(a) >= 4
                nfu = a{3};
                nfy = a{4};
            else
                nfu = min(nu2, ny1);
                nfy = min(ny2, nu1);
            end
            i1 = inn(a{1}, nu1);
            o1 = outn(a{1}, ny1);
            i2 = inn(a{2}, nu2);
            o2 = outn(a{2}, ny2);
            in = [i1(1:nu1 - nfy); i2(nfu + 1:end)];
            out = [o1(1:ny1 - nfu); o2(nfy + 1:end)];
        end
    case {'getLoopTransfer', 'getSensitivity', 'getCompSensitivity'}
        % the channels of the analysis location(s)
        if numel(a) >= 2
            L = ap_locations(a{1});
            in = L(sel(a{2}, L));
            out = in;
        end
    case 'getIOTransfer'
        % the named inputs and outputs: signals of the model or locations
        if numel(a) >= 3
            L = [inn(a{1}, -1); outn(a{1}, -1); ap_locations(a{1})];
            in = unique_stable(L(sel(a{2}, L)));
            out = unique_stable(L(sel(a{3}, L)));
        end
    otherwise
        % same channels as the first model: conversions, feedback,
        % minreal, c2d, uminus, ...
        k = find(mods, 1);
        if ~isempty(k)
            in = inn(a{k}, nu);
            out = outn(a{k}, ny);
        end
end
changed = false;
if iscell(in) && numel(in) == nu && any(~cellfun(@isempty, in))
    m.InputName = in(:);
    changed = true;
end
if iscell(out) && numel(out) == ny && any(~cellfun(@isempty, out))
    m.OutputName = out(:);
    changed = true;
end
if changed
    R = ctrl_onew(class(R), p, m);
end
end

function L = ap_locations(x)
% channel names of the analysis points of a model (Location)
L = cell(0, 1);
if ~isobject(x)
    return;
end
[p, m] = ctrl_odata(x);
if ~isfield(p, 'blk') || isempty(p.blk)
    return;
end
for k = 1:numel(p.blk)
    b = p.blk(k);
    if b.type ~= 2
        continue;
    end
    loc = {};
    if strcmp(class(x), 'AnalysisPoint')
        loc = ctrl_oget(x, 'Location');
    elseif isfield(m, 'reg_') && b.id <= numel(m.reg_.objs)
        o = m.reg_.objs{b.id};
        if isobject(o)
            loc = ctrl_oget(o, 'Location');
        elseif isstruct(o) && isfield(o, 'Location')
            loc = o.Location;
        end
    end
    L = [L; loc(:)]; %#ok<AGROW>
end
end

function c = unique_stable(c)
keep = true(size(c));
for i = 2:numel(c)
    keep(i) = ~any(strcmp(c(1:i - 1), c{i}));
end
c = c(keep);
end

function [ny, nu] = dims_of(x)
if isobject(x)
    [ny, nu] = ctrl_dims(ctrl_odata(x));
else
    [ny, nu] = size(x);
end
end

function c = inn(x, n)
% input names of an operand (numbers: none); n = expected count (-1: any)
[ny, nu] = dims_of(x); %#ok<ASGLU>
if isobject(x) && ctrl_ismodel(x)
    c = ctrl_oget(x, 'InputName');
else
    c = repmat({''}, nu, 1);
end
if n >= 0 && numel(c) ~= n
    c = repmat({''}, n, 1);
end
end

function c = outn(x, n)
[ny, nu] = dims_of(x); %#ok<ASGLU>
if isobject(x) && ctrl_ismodel(x)
    c = ctrl_oget(x, 'OutputName');
else
    c = repmat({''}, ny, 1);
end
if n >= 0 && numel(c) ~= n
    c = repmat({''}, n, 1);
end
end

function c = merge(a, b)
% names that agree, or are set on one side only; else ''
c = a;
for i = 1:numel(c)
    if isempty(c{i})
        c{i} = b{i};
    elseif ~isempty(b{i}) && ~strcmp(c{i}, b{i})
        c{i} = '';
    end
end
end

function c = cat_names(a, which)
c = cell(0, 1);
for i = 1:numel(a)
    if strcmp(which, 'in')
        c = [c; inn(a{i}, -1)]; %#ok<AGROW>
    else
        c = [c; outn(a{i}, -1)]; %#ok<AGROW>
    end
end
end

function k = sel(s, names)
% channels a subscript selects: indices, logical, ':', names (a name
% also selects its vector channels name(1), name(2), ...)
n = numel(names);
if ischar(s) && strcmp(s, ':')
    k = 1:n;
elseif islogical(s)
    k = find(s(:)');
elseif isnumeric(s)
    k = double(s(:)');
else
    if ischar(s)
        s = {s};
    end
    k = zeros(1, 0);
    for i = 1:numel(s)
        hit = find(strcmp(names, s{i}));
        if isempty(hit)
            pat = ['^' regexptranslate('escape', s{i}) '\(\d+\)$'];
            hit = find(~cellfun(@isempty, regexp(names, pat, 'once')));
        end
        k = [k, hit(:)']; %#ok<AGROW>
    end
end
k = k(k >= 1 & k <= n);
end

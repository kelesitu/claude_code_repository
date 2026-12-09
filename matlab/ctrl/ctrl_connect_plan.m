function [P, nv, in_src, out_src, reg, vin, zout] = ctrl_connect_plan(a, reg)
%CTRL_CONNECT_PLAN  Resolve connect(blk1, ..., blkN, inputs, outputs[, APs])
%   signal names into the index plan used by ctrl_mex('connect', ...).
%
%   [P, nv, in_src, out_src, reg, vin, zout] = ctrl_connect_plan(args, reg)
%
%   P       : packed blocks (ctrl_pack), plus one AnalysisPoint block
%             'AnalysisPoints_' holding every location in APs (as MATLAB)
%   nv      : number of external inputs (numel(vin))
%   in_src  : for every block input channel (blocks in order), 0-based
%             source: j >= 0 block output channel j, -2-k external input
%             k (0-based), -1 unconnected
%   out_src : the same for every external output
%   vin/zout: expanded external input / output names
%
%   Names are expanded as MATLAB does for vector signals: 'u' matches 'u'
%   or 'u(1)', 'u(2)', ... An external input with the name of a block
%   output is injected additively (R2019b reference data): every block
%   input reading that signal gets (block output + external input), while
%   an external output of that name still measures the block output. This
%   is done with one static sum block appended after the other blocks.
%   This is the job the converter will do once, at conversion time;
%   ctrl_mex('connect') then only follows indices.

if nargin < 2 || isempty(reg)
    reg = ctrl_reg();
end
ism = cellfun(@ctrl_ismodel, a);
nb = find(~ism, 1) - 1;
if isempty(nb)
    error('ctrl:arg', 'connect: inputs and outputs are missing');
end
blocks = a(1:nb);
rest = a(nb+1:end);
if any(ism(nb+1:end)) || numel(rest) < 2 || numel(rest) > 3 || ...
        ~all(cellfun(@(x) ischar(x) || iscellstr(x) || isstring(x), rest))
    error('ctrl:unsupported', 'connect: only connect(blocks..., inputs, outputs[, APs]) is supported');
end

ins = cell(1, nb);
outs = cell(1, nb);
P = cell(1, nb);
% with generalized blocks or analysis points the result is an LFT: the
% delays of ss/tf/zpk blocks become delay blocks (ctrl_pack 'lft');
% otherwise the field delay (dconnect)
lf = numel(rest) == 3 || any(cellfun(@(x) any(strcmp(class(x), ...
    {'genss', 'uss', 'tunableGain', 'AnalysisPoint', 'ultidyn'})), blocks));
for k = 1:nb
    ins{k} = row(blocks{k}.InputName);
    outs{k} = row(blocks{k}.OutputName);
    if lf && any(strcmp(class(blocks{k}), {'ss', 'tf', 'zpk'}))
        [P{k}, reg] = ctrl_pack(blocks{k}, reg, 'lft');
    elseif any(strcmp(class(blocks{k}), {'ss', 'tf', 'zpk'}))
        [P{k}, reg] = ctrl_pack(blocks{k}, reg, true);   % delays: field delay
    else
        [P{k}, reg] = ctrl_pack(blocks{k}, reg);
    end
end
universe = unique([ins{:}, outs{:}]);
universe = universe(~strcmp(universe, ''));

if numel(rest) == 3
    % MATLAB puts all locations into one AnalysisPoint block named
    % 'AnalysisPoints_', the expanded location names sorted as text:
    % u(1), u(10), u(11), u(2), ... (R2019b reference data)
    Ts = blocks{1}.Ts;
    aps = row(rest{3});
    locs = {};
    for i = 1:numel(aps)
        sig = expand(aps{i}, universe);
        if isempty(sig)
            error('ctrl:arg', 'connect: unknown analysis point location "%s"', aps{i});
        end
        locs = [locs, sig]; %#ok<AGROW>
    end
    locs = reshape(unique(locs), 1, []);
    allins = [ins{:}];
    allouts = [outs{:}];
    for i = 1:numel(locs)
        if ~any(strcmp(allins, locs{i})) || ~any(strcmp(allouts, locs{i}))
            error('ctrl:arg', ['The analysis location "%s" must appear as both ' ...
                'a block input and a block output.'], locs{i});
        end
    end
    for k = 1:numel(outs)
        hit = ismember(outs{k}, locs);
        outs{k}(hit) = strcat(outs{k}(hit), '#ap');
    end
    [id, reg] = ctrl_reg(reg, 'AnalysisPoints_', struct('Location', {locs}));
    n = numel(locs);
    P{end+1} = ctrl_lftblock(2, id, eye(n), Ts);
    ins{end+1} = strcat(locs, '#ap');
    outs{end+1} = locs;
end

vin = expand_all(row(rest{1}), universe);
zout = expand_all(row(rest{2}), universe);
nv = numel(vin);

% external inputs that are also block outputs: additive injection
inj = vin(ismember(vin, [outs{:}]));
inj = inj(:)';
if ~isempty(inj)
    m = numel(inj);
    for k = 1:numel(ins)
        hit = ismember(ins{k}, inj);
        ins{k}(hit) = strcat(ins{k}(hit), '#inj');
    end
    [P{end+1}, reg] = ctrl_pack(ss([eye(m), eye(m)]), reg);
    ins{end+1} = [inj, strcat(inj, '#ext')];
    outs{end+1} = strcat(inj, '#inj');
end

flat = [outs{:}];
allin = [ins{:}];
in_src = -ones(1, numel(allin));
for i = 1:numel(allin)
    n = allin{i};
    if isempty(n)
        continue;
    end
    j = find(strcmp(flat, n), 1);
    if ~isempty(j)
        in_src(i) = j - 1;
        continue;
    end
    if numel(n) > 4 && strcmp(n(end-3:end), '#ext')
        n = n(1:end-4);
    end
    k = find(strcmp(vin, n), 1);
    if ~isempty(k)
        in_src(i) = -1 - k;
    end
end
out_src = zeros(1, numel(zout));
for o = 1:numel(zout)
    j = find(strcmp(flat, zout{o}), 1);
    if ~isempty(j)
        out_src(o) = j - 1;
    else
        k = find(strcmp(vin, zout{o}), 1);
        if isempty(k)
            error('ctrl:arg', 'connect: output "%s" is not produced by any block', zout{o});
        end
        out_src(o) = -1 - k;
    end
end
end

function c = row(x)
if ischar(x) || isstring(x)
    c = cellstr(x);
else
    c = x;
end
c = reshape(c, 1, []);
end

function s = expand(name, universe)
if any(strcmp(universe, name))
    s = {name};
    return;
end
tok = regexp(universe, ['^' regexptranslate('escape', name) '\((\d+)\)$'], 'tokens', 'once');
hit = ~cellfun(@isempty, tok);
s = universe(hit);
idx = cellfun(@(t) str2double(t{1}), tok(hit));
[~, order] = sort(idx);
s = reshape(s(order), 1, []);
end

function v = expand_all(names, universe)
v = {};
for i = 1:numel(names)
    e = expand(names{i}, universe);
    if isempty(e)
        error('ctrl:arg', 'connect: unknown signal "%s"', names{i});
    end
    v = [v, e]; %#ok<AGROW>
end
end

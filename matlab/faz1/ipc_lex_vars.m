function v = ipc_lex_vars(src)
%IPC_LEX_VARS  Names that src assigns somewhere (for ipc_lex's command-
%   syntax test): x = ..., x(...)/x{...}/x.f = ..., [a, b] = ..., function
%   inputs and outputs, global/persistent names, catch identifiers. A name
%   too many only makes a command-syntax statement read as an expression.

src = char(src);
v = {};
ix = '(?:\((?:[^()]|\([^()]*\))*\)|\{(?:[^{}]|\{[^{}]*\})*\}|\.[A-Za-z]\w*)*';
t = regexp(src, ['(?<![\w.])([A-Za-z]\w*)\s*' ix '\s*=(?!=)'], 'tokens');
v = [v, cellfun(@(c) c{1}, t, 'UniformOutput', false)];
t = regexp(src, '\[([^\[\]=]*)\]\s*=(?!=)', 'tokens');
for i = 1:numel(t)
    v = [v, regexp(t{i}{1}, '(?<![\w.])[A-Za-z]\w*', 'match')]; %#ok<AGROW>
end
t = regexp(src, '(?m)^\s*function\b([^\n%]*)', 'tokens');
for i = 1:numel(t)
    v = [v, regexp(t{i}{1}, '(?<![\w.])[A-Za-z]\w*', 'match')]; %#ok<AGROW>
end
t = regexp(src, '(?m)(?:^|[,;])\s*(?:global|persistent)\s+([^\n%;,]*)', 'tokens');
for i = 1:numel(t)
    v = [v, regexp(t{i}{1}, '[A-Za-z]\w*', 'match')]; %#ok<AGROW>
end
t = regexp(src, '(?m)(?:^|[,;])\s*catch\s+([A-Za-z]\w*)', 'tokens');
v = [v, cellfun(@(c) c{1}, t, 'UniformOutput', false)];
v = unique(v);
end

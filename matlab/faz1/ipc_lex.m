function T = ipc_lex(src, vars)
%IPC_LEX  Tokens of MATLAB source text (Faz1 converter front end).
%   T = ipc_lex(src) splits the character vector src (a whole file) into
%   tokens. T.k (kind), T.s (text) are cell rows, T.ln (line), T.col
%   (column) and T.sp (whitespace before the token) numeric/logical rows
%   of the same length; the last token has kind 'eof'.
%
%   T = ipc_lex(src, vars): vars (cellstr) are names known to be
%   variables. MATLAB reads a statement that starts with an identifier
%   followed by whitespace and an argument that is not an operator
%   followed by whitespace as command syntax (hold on, format long)
%   unless the identifier is a variable. Without vars the names are
%   collected from the assignments in src (ipc_lex_vars).
%
%   Kinds:
%     'id'    identifier            'kw'    keyword (iskeyword)
%     'num'   number (with i/j)     'str'   '...' (text without quotes)
%     'dstr'  "..."                 'op'    operator or punctuation
%     'nl'    end of line           'endi'  end inside an index
%     'cmd'   command-syntax name   'carg'  command-syntax argument
%     'eof'
%   Inside [] and cell-array {} MATLAB separates elements by whitespace;
%   those separators are inserted as ',' tokens (sp true). A ')' that
%   closes the parameters of an anonymous function has text ')'.
%   Comments, block comments (%{ ... %}) and continuations (...) are
%   dropped; a continuation joins the lines (no 'nl').
%
%   Errors: error('ipc:lex', 'satir %d: ...').

if nargin < 2
    vars = ipc_lex_vars(src);
end
src = char(src);
lines = regexp(src, '\r?\n', 'split');
nmax = 2 * numel(src) + numel(lines) + 16;
K = cell(1, nmax);
S = cell(1, nmax);
LN = zeros(1, nmax);
CO = zeros(1, nmax);
SP = false(1, nmax);
nt = 0;
kwlist = {'break', 'case', 'catch', 'classdef', 'continue', 'else', 'elseif', 'end', ...
    'for', 'function', 'global', 'if', 'otherwise', 'parfor', 'persistent', 'return', ...
    'spmd', 'switch', 'try', 'while'};
ops2 = {'.^', '.''', '.*', './', '.\', '==', '~=', '<=', '>=', '&&', '||'};
numre = ['^(?:0[xX][0-9a-fA-F]+(?:[su](?:8|16|32|64))?|' ...
    '(?:\d+(?:\.(?![*/\\^''])\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?)(?:[ijIJ](?![A-Za-z0-9_]))?'];
stk = '';          % '(' paren/index, 'a' anonymous parameters, '[' matrix,
                   % 'c' cell array, 'b' index brace
bc = 0;            % block comment depth
cont = false;      % previous line ended with ...
prevEnd = false;   % previous token ends a value
stmt = true;       % at the start of a statement
lastAt = false;    % previous token is '@'

for li = 1:numel(lines)
    L = lines{li};
    t = strtrim(L);
    if strcmp(t, '%{') && ~cont
        bc = bc + 1;
        continue;
    end
    if bc > 0
        if strcmp(t, '%}')
            bc = bc - 1;
        end
        continue;
    end
    n = numel(L);
    p = 1;
    sp = cont;
    cont = false;
    while p <= n
        c = L(p);
        if c == ' ' || c == sprintf('\t') || c == sprintf('\f')
            sp = true;
            p = p + 1;
            continue;
        end
        if c == '%'
            break;
        end
        if c == '.' && p + 2 <= n && L(p + 1) == '.' && L(p + 2) == '.'
            cont = true;
            break;
        end
        mctx = ~isempty(stk) && (stk(end) == '[' || stk(end) == 'c');
        kind = '';
        txt = '';
        len = 1;
        vbeg = false;
        vend = false;
        if isletter(c)
            q = p;
            while q < n && (isletter(L(q + 1)) || isdigitc(L(q + 1)) || L(q + 1) == '_')
                q = q + 1;
            end
            txt = L(p:q);
            len = q - p + 1;
            if any(strcmp(txt, kwlist))
                if strcmp(txt, 'end') && (any(stk == '(') || any(stk == 'b'))
                    kind = 'endi';
                    vbeg = true;
                    vend = true;
                else
                    kind = 'kw';
                end
            else
                if stmt && isempty(stk) && ~any(strcmp(txt, vars)) && iscmd(L, q + 1)
                    % command syntax: name and whitespace-separated words
                    nt = nt + 1; K{nt} = 'cmd'; S{nt} = txt; LN(nt) = li; CO(nt) = p; SP(nt) = sp;
                    [args, cols, q2] = cmdargs(L, q + 1, li);
                    for ia = 1:numel(args)
                        nt = nt + 1; K{nt} = 'carg'; S{nt} = args{ia}; LN(nt) = li;
                        CO(nt) = cols(ia); SP(nt) = true;
                    end
                    p = q2;
                    sp = false;
                    prevEnd = false;
                    stmt = false;
                    lastAt = false;
                    continue;
                end
                kind = 'id';
                vbeg = true;
                vend = true;
            end
        elseif isdigitc(c) || (c == '.' && p < n && isdigitc(L(p + 1)))
            m = regexp(L(p:end), numre, 'match', 'once');
            if isempty(m)
                error('ipc:lex', 'satir %d: sayi okunamadi (sutun %d)', li, p);
            end
            kind = 'num';
            txt = m;
            len = numel(m);
            vbeg = true;
            vend = true;
        elseif c == ''''
            if prevEnd && (~sp || ~mctx)
                kind = 'op';
                txt = '''';
                vend = true;
            else
                [txt, len] = strlit(L, p, '''', li);
                kind = 'str';
                vbeg = true;
                vend = true;
            end
        elseif c == '"'
            [txt, len] = strlit(L, p, '"', li);
            kind = 'dstr';
            vbeg = true;
            vend = true;
        else
            kind = 'op';
            if p < n && any(strcmp(L(p:p + 1), ops2))
                txt = L(p:p + 1);
                len = 2;
                vend = strcmp(txt, '.''');
            else
                txt = c;
                switch c
                    case {'+', '-'}
                        vbeg = p < n && ~any(L(p + 1) == sprintf(' \t'));
                    case {'~', '!', '(', '[', '{', '@'}
                        vbeg = true;
                    case {')', ']', '}'}
                        vend = ~(c == ')' && ~isempty(stk) && stk(end) == 'a');
                    case {'*', '/', '\', '^', '<', '>', '&', '|', '=', ':', ',', ';', '.'}
                    otherwise
                        error('ipc:lex', 'satir %d: beklenmeyen karakter (kod %d, sutun %d)', ...
                            li, double(c), p);
                end
            end
        end
        % element separator from whitespace in [] and cell {}
        if sp && mctx && prevEnd && vbeg
            nt = nt + 1; K{nt} = 'op'; S{nt} = ','; LN(nt) = li; CO(nt) = p; SP(nt) = true;
            prevEnd = false;
        end
        % brackets
        if strcmp(kind, 'op') && len == 1
            switch c
                case '('
                    if lastAt
                        stk(end + 1) = 'a';
                    else
                        stk(end + 1) = '(';
                    end
                case '['
                    stk(end + 1) = '[';
                case '{'
                    if prevEnd && (~sp || ~mctx)
                        stk(end + 1) = 'b';
                    else
                        stk(end + 1) = 'c';
                    end
                case {')', ']', '}'}
                    if isempty(stk)
                        error('ipc:lex', 'satir %d: eslesmeyen %s', li, c);
                    end
                    o = stk(end);
                    if (c == ')' && ~any(o == '(a')) || (c == ']' && o ~= '[') || ...
                            (c == '}' && ~any(o == 'bc'))
                        error('ipc:lex', 'satir %d: eslesmeyen %s', li, c);
                    end
                    stk(end) = [];
            end
        end
        nt = nt + 1; K{nt} = kind; S{nt} = txt; LN(nt) = li; CO(nt) = p; SP(nt) = sp;
        prevEnd = vend;
        lastAt = strcmp(kind, 'op') && strcmp(txt, '@');
        stmt = (strcmp(kind, 'op') && isempty(stk) && (strcmp(txt, ';') || strcmp(txt, ','))) || ...
            (strcmp(kind, 'kw') && any(strcmp(txt, {'else', 'try', 'otherwise'})));
        p = p + len;
        sp = false;
    end
    if ~cont
        nt = nt + 1; K{nt} = 'nl'; S{nt} = ''; LN(nt) = li; CO(nt) = n + 1; SP(nt) = false;
        prevEnd = false;
        stmt = true;
        lastAt = false;
    end
end
if bc > 0
    error('ipc:lex', 'satir %d: kapanmayan blok yorum', numel(lines));
end
if ~isempty(stk)
    error('ipc:lex', 'satir %d: kapanmayan parantez (%s)', numel(lines), stk(end));
end
nt = nt + 1; K{nt} = 'eof'; S{nt} = ''; LN(nt) = numel(lines); CO(nt) = 1; SP(nt) = false;
T = struct('k', {K(1:nt)}, 's', {S(1:nt)}, 'ln', LN(1:nt), 'col', CO(1:nt), 'sp', SP(1:nt));
end

function t = isdigitc(c)
t = c >= '0' && c <= '9';
end

function [txt, len] = strlit(L, p, q, li)
% '...' or "..." starting at L(p); doubled quotes stand for one
n = numel(L);
k = p + 1;
buf = '';
while true
    e = find(L(k:end) == q, 1);
    if isempty(e)
        error('ipc:lex', 'satir %d: kapanmayan metin', li);
    end
    e = k + e - 1;
    buf = [buf, L(k:e - 1)]; %#ok<AGROW>
    if e < n && L(e + 1) == q
        buf(end + 1) = q; %#ok<AGROW>
        k = e + 2;
    else
        break;
    end
end
txt = buf;
len = e - p + 1;
end

function t = iscmd(L, q)
% MATLAB's command-syntax test after the identifier ending at q - 1
t = false;
n = numel(L);
if q > n || ~any(L(q) == sprintf(' \t'))
    return;
end
r = strtrim(L(q:end));
if isempty(r) || any(r(1) == '%,;([{')
    return;
end
if r(1) == '=' && ~(numel(r) > 1 && r(2) == '=')
    return;                   % assignment
end
if numel(r) >= 3 && strcmp(r(1:3), '...')
    return;
end
ops = {'==', '~=', '<=', '>=', '&&', '||', '.*', './', '.\', '.^', '+', '-', '*', '/', ...
    '\', '^', '<', '>', '&', '|', ':'};
for i = 1:numel(ops)
    o = ops{i};
    if numel(r) >= numel(o) && strcmp(r(1:numel(o)), o)
        % an operator followed by whitespace: an expression
        t = ~(numel(r) == numel(o) || any(r(numel(o) + 1) == sprintf(' \t')));
        return;
    end
end
t = true;
end

function [args, cols, q] = cmdargs(L, q, li)
% words of a command-syntax statement up to an unquoted , ; or %
args = {};
cols = [];
n = numel(L);
while q <= n
    c = L(q);
    if any(c == sprintf(' \t'))
        q = q + 1;
        continue;
    end
    if c == '%' || c == ',' || c == ';'
        break;
    end
    w = '';
    c0 = q;
    while q <= n && ~any(L(q) == [' ', char(9), ',;%'])
        if L(q) == ''''
            [s, len] = strlit(L, q, '''', li);
            w = [w, s]; %#ok<AGROW>
            q = q + len;
        else
            w(end + 1) = L(q); %#ok<AGROW>
            q = q + 1;
        end
    end
    args{end + 1} = w; %#ok<AGROW>
    cols(end + 1) = c0; %#ok<AGROW>
end
end

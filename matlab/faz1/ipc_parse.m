function P = ipc_parse(src)
%IPC_PARSE  Syntax tree of a MATLAB file (Faz1 converter front end).
%   P = ipc_parse(src), src the text of a .m file (character vector):
%     P.funcs   cell of 'function' nodes in file order (nested functions
%               inside their parent);
%     P.script  'block' node of the script statements ([] in a function
%               file);
%     P.endfun  true when the functions are closed by end;
%     P.nlines  number of lines; P.ncode lines with code (not blank or
%               comment only).
%
%   Every node is a struct with the fields
%     k   kind (below)    ln  line    s  text    a  cell of child nodes
%     v   cell of names (function inputs/outputs, global, command args)
%
%   Expressions:
%     num (s: literal)   str ('...')   dstr ("...")   id (s: name)
%     end (index end)    colon (bare : in an index)
%     binop (s: + - * / \ .* ./ .\ ^ .^ == ~= < <= > >= & | && ||, a: {l, r})
%     unop (s: - + ~, a: {x})       postfix (s: ' .', a: {x})
%     range (a: {from, to} or {from, step, to})
%     index (s: '()' or '{}', a: {base, args...})
%     field (s: name, a: {base})    dynfield (a: {base, name expr})
%     matrix / cell (a: rows; a row is a 'row' node, a: its elements)
%     paren (a: {x})   fhandle (s: name)
%     anon (v: parameters ('~' kept), a: {body})
%   Statements (s = 'p' when the result is displayed: no semicolon):
%     expr (a: {e})    assign (a: {lhs, rhs})
%     massign (a: {lhs1, ..., lhsN, rhs}; an ignored output is 'tilde')
%     if (a: {cond1, block1, cond2, block2, ..., [else block]})
%     for / parfor (a: {var id, range, block})   while (a: {cond, block})
%     switch (a: {expr, case..., [otherwise]})
%     case (a: {expr, block})   otherwise (a: {block})
%     try (s: catch identifier or '', a: {block, catch block})
%     break  continue  return  global / persistent (v: names)
%     cmd (v: {name, arguments...})  block (a: statements)
%     function (s: name, v: {outputs, inputs}, a: {block, nested...})
%
%   Errors: error('ipc:parse', 'satir %d: ...') (no identifiers in the
%   message) and the ipc:lex errors.

src = char(src);
T = ipc_lex(src);
code = ~strcmp(T.k, 'nl') & ~strcmp(T.k, 'eof');
P = struct('funcs', {{}}, 'script', [], 'endfun', false, 'nlines', max(T.ln), ...
    'ncode', numel(unique(T.ln(code))));
iskw = strcmp(T.k, 'kw');
if any(iskw & strcmp(T.s, 'classdef'))
    error('ipc:parse', 'satir %d: classdef desteklenmiyor', T.ln(find(iskw & strcmp(T.s, 'classdef'), 1)));
end
nopen = sum(iskw & ismember(T.s, {'if', 'for', 'parfor', 'while', 'switch', 'try', 'spmd'}));
nfun = sum(iskw & strcmp(T.s, 'function'));
nend = sum(iskw & strcmp(T.s, 'end'));
if nend == nopen + nfun && nfun > 0
    endfun = true;
elseif nend == nopen
    endfun = false;
else
    error('ipc:parse', 'satir %d: end sayisi bloklarla uyusmuyor', max(T.ln));
end
P.endfun = endfun;
k = skipsep(T, 1);
if ~iskwk(T, k, 'function')
    [P.script, k] = pblock(T, k, {'function'}, endfun);
end
while ~strcmp(T.k{k}, 'eof')
    if ~iskwk(T, k, 'function')
        error('ipc:parse', 'satir %d: fonksiyon bekleniyordu', T.ln(k));
    end
    [f, k] = pfunction(T, k, endfun);
    P.funcs{end + 1} = f;
    k = skipsep(T, k);
end
end

% ---------------------------------------------------------------- nodes

function n = mk(kind, ln, s, a, v)
if nargin < 4
    a = {};
end
if nargin < 5
    v = {};
end
n = struct('k', kind, 'ln', ln, 's', s, 'a', {a}, 'v', {v});
end

function t = isop(T, k, s)
t = strcmp(T.k{k}, 'op') && strcmp(T.s{k}, s);
end

function t = iskwk(T, k, s)
t = strcmp(T.k{k}, 'kw') && strcmp(T.s{k}, s);
end

function k = expect(T, k, s)
if ~isop(T, k, s)
    perr(T, k, sprintf('''%s'' bekleniyordu', s));
end
k = k + 1;
end

function perr(T, k, msg)
switch T.k{k}
    case {'op', 'kw'}
        what = sprintf('%s ''%s''', T.k{k}, T.s{k});
    otherwise
        what = T.k{k};
end
error('ipc:parse', 'satir %d: %s (gelen: %s)', T.ln(k), msg, what);
end

function k = skipsep(T, k)
while strcmp(T.k{k}, 'nl') || isop(T, k, ';') || isop(T, k, ',')
    k = k + 1;
end
end

% ----------------------------------------------------------- statements

function [b, k] = pblock(T, k, stops, endfun)
% statements up to a keyword in stops (not consumed) or eof
ln = T.ln(k);
st = {};
while true
    k = skipsep(T, k);
    if strcmp(T.k{k}, 'eof')
        break;
    end
    if strcmp(T.k{k}, 'kw') && any(strcmp(T.s{k}, stops))
        break;
    end
    if iskwk(T, k, 'function')
        break;                    % next or nested function: the caller decides
    end
    [s, k] = pstatement(T, k, endfun);
    st{end + 1} = s; %#ok<AGROW>
end
b = mk('block', ln, '', st);
end

function [s, k] = pstatement(T, k, endfun)
ln = T.ln(k);
if strcmp(T.k{k}, 'cmd')
    v = {};
    k0 = k;
    k = k + 1;
    while strcmp(T.k{k}, 'carg')
        v{end + 1} = T.s{k}; %#ok<AGROW>
        k = k + 1;
    end
    s = mk('cmd', ln, '', {}, [{T.s{k0}}, v]);
    [s, k] = term(T, k, s);
    return;
end
if strcmp(T.k{k}, 'kw')
    switch T.s{k}
        case 'if'
            a = {};
            k = k + 1;
            while true
                [c, k] = pexpr(T, k);
                [b, k] = pblock(T, k, {'elseif', 'else', 'end'}, endfun);
                a = [a, {c, b}]; %#ok<AGROW>
                if iskwk(T, k, 'elseif')
                    k = k + 1;
                    continue;
                end
                break;
            end
            if iskwk(T, k, 'else')
                [b, k] = pblock(T, k + 1, {'end'}, endfun);
                a{end + 1} = b;
            end
            k = kwend(T, k);
            s = mk('if', ln, '', a);
        case {'for', 'parfor'}
            kind = T.s{k};
            k = k + 1;
            par = isop(T, k, '(');
            if par
                k = k + 1;
            end
            if ~strcmp(T.k{k}, 'id')
                perr(T, k, 'dongu degiskeni bekleniyordu');
            end
            v = mk('id', T.ln(k), T.s{k});
            k = expect(T, k + 1, '=');
            [r, k] = pexpr(T, k);
            if par
                if isop(T, k, ',')     % parfor (i = 1:n, M)
                    [~, k] = pexpr(T, k + 1);
                end
                k = expect(T, k, ')');
            end
            [b, k] = pblock(T, k, {'end'}, endfun);
            k = kwend(T, k);
            s = mk(kind, ln, '', {v, r, b});
        case 'while'
            [c, k] = pexpr(T, k + 1);
            [b, k] = pblock(T, k, {'end'}, endfun);
            k = kwend(T, k);
            s = mk('while', ln, '', {c, b});
        case 'switch'
            [e, k] = pexpr(T, k + 1);
            a = {e};
            k = skipsep(T, k);
            while iskwk(T, k, 'case')
                lc = T.ln(k);
                [c, k] = pexpr(T, k + 1);
                [b, k] = pblock(T, k, {'case', 'otherwise', 'end'}, endfun);
                a{end + 1} = mk('case', lc, '', {c, b}); %#ok<AGROW>
            end
            if iskwk(T, k, 'otherwise')
                lc = T.ln(k);
                [b, k] = pblock(T, k + 1, {'end'}, endfun);
                a{end + 1} = mk('otherwise', lc, '', {b});
            end
            k = kwend(T, k);
            s = mk('switch', ln, '', a);
        case 'try'
            [b, k] = pblock(T, k + 1, {'catch', 'end'}, endfun);
            id = '';
            cb = mk('block', T.ln(k), '', {});
            if iskwk(T, k, 'catch')
                lcat = T.ln(k);
                k = k + 1;
                if strcmp(T.k{k}, 'id') && T.ln(k) == lcat && ...
                        (strcmp(T.k{k + 1}, 'nl') || isop(T, k + 1, ';') || isop(T, k + 1, ','))
                    id = T.s{k};
                    k = k + 1;
                end
                [cb, k] = pblock(T, k, {'end'}, endfun);
            end
            k = kwend(T, k);
            s = mk('try', ln, id, {b, cb});
        case {'break', 'continue', 'return'}
            s = mk(T.s{k}, ln, '');
            [s, k] = term(T, k + 1, s);
        case {'global', 'persistent'}
            kind = T.s{k};
            k = k + 1;
            v = {};
            while strcmp(T.k{k}, 'id')
                v{end + 1} = T.s{k}; %#ok<AGROW>
                k = k + 1;
            end
            s = mk(kind, ln, '', {}, v);
            [s, k] = term(T, k, s);
        case 'spmd'
            perr(T, k, 'spmd desteklenmiyor');
        otherwise
            perr(T, k, 'beklenmeyen anahtar sozcuk');
    end
    return;
end
% [a, b] = ... ?
if isop(T, k, '[')
    j = k + 1;
    d = 1;
    while d > 0
        if strcmp(T.k{j}, 'eof')
            break;
        end
        if strcmp(T.k{j}, 'op')
            switch T.s{j}
                case {'(', '[', '{'}
                    d = d + 1;
                case {')', ']', '}'}
                    d = d - 1;
            end
        end
        j = j + 1;
    end
    if isop(T, j, '=')
        a = {};
        k = k + 1;
        while ~isop(T, k, ']')
            if isop(T, k, ',')
                k = k + 1;
            elseif isop(T, k, '~')
                a{end + 1} = mk('tilde', T.ln(k), ''); %#ok<AGROW>
                k = k + 1;
            else
                [e, k] = ppostfix(T, k);
                chklhs(T, k, e);
                a{end + 1} = e; %#ok<AGROW>
            end
        end
        k = expect(T, k + 1, '=');
        [r, k] = pexpr(T, k);
        s = mk('massign', ln, '', [a, {r}]);
        [s, k] = term(T, k, s);
        return;
    end
end
[e, k] = pexpr(T, k);
if isop(T, k, '=')
    chklhs(T, k, e);
    [r, k] = pexpr(T, k + 1);
    s = mk('assign', ln, '', {e, r});
else
    s = mk('expr', ln, '', {e});
end
[s, k] = term(T, k, s);
end

function k = kwend(T, k)
if ~iskwk(T, k, 'end')
    perr(T, k, 'end bekleniyordu');
end
k = k + 1;
if ~(strcmp(T.k{k}, 'nl') || strcmp(T.k{k}, 'eof') || isop(T, k, ';') || isop(T, k, ',') || ...
        strcmp(T.k{k}, 'kw'))
    perr(T, k, 'end sonrasi beklenmeyen');
end
end

function [s, k] = term(T, k, s)
% statement end: ; (quiet), , or newline (displayed); a keyword may
% follow directly on the line (if x, y, end)
if isop(T, k, ';')
    k = k + 1;
elseif isop(T, k, ',') || strcmp(T.k{k}, 'nl') || strcmp(T.k{k}, 'eof')
    s.s = 'p';
    if ~strcmp(T.k{k}, 'eof')
        k = k + 1;
    end
elseif strcmp(T.k{k}, 'kw')
    s.s = 'p';
else
    perr(T, k, 'deyim sonu bekleniyordu');
end
end

function chklhs(T, k, e)
x = e;
while any(strcmp(x.k, {'index', 'field', 'dynfield'}))
    x = x.a{1};
end
if ~strcmp(x.k, 'id')
    perr(T, k, 'atamanin sol tarafi gecersiz');
end
end

function [f, k] = pfunction(T, k, endfun)
ln = T.ln(k);
k = k + 1;
outs = {};
if isop(T, k, '[')
    k = k + 1;
    while ~isop(T, k, ']')
        if isop(T, k, ',')
            k = k + 1;
        elseif strcmp(T.k{k}, 'id')
            outs{end + 1} = T.s{k}; %#ok<AGROW>
            k = k + 1;
        else
            perr(T, k, 'cikis adi bekleniyordu');
        end
    end
    k = expect(T, k + 1, '=');
elseif strcmp(T.k{k}, 'id') && isop(T, k + 1, '=')
    outs = {T.s{k}};
    k = k + 2;
end
if ~strcmp(T.k{k}, 'id') && ~strcmp(T.k{k}, 'cmd')
    perr(T, k, 'fonksiyon adi bekleniyordu');
end
name = T.s{k};
k = k + 1;
while isop(T, k, '.')
    name = [name, '.', T.s{k + 1}]; %#ok<AGROW>
    k = k + 2;
end
while strcmp(T.k{k}, 'carg')       % 'function name' read as a command
    k = k + 1;
end
ins = {};
if isop(T, k, '(')
    k = k + 1;
    while ~isop(T, k, ')')
        if isop(T, k, ',')
            k = k + 1;
        elseif strcmp(T.k{k}, 'id') || isop(T, k, '~')
            ins{end + 1} = T.s{k}; %#ok<AGROW>
            k = k + 1;
        else
            perr(T, k, 'giris adi bekleniyordu');
        end
    end
    k = k + 1;
end
[b, k] = pblock(T, k, {'end'}, endfun);
a = {b};
if endfun
    while iskwk(T, k, 'function')
        [g, k] = pfunction(T, k, endfun);
        a{end + 1} = g; %#ok<AGROW>
        [b2, k] = pblock(T, k, {'end'}, endfun);
        a{1}.a = [a{1}.a, b2.a];
    end
    k = kwend(T, k);
end
f = mk('function', ln, name, a, {outs, ins});
end

% ---------------------------------------------------------- expressions

function [e, k] = pexpr(T, k)
[e, k] = pbin(T, k, 1);
end

function [e, k] = pbin(T, k, lev)
% binary levels, loosest first: || && | & comparison : + - (then * /)
levs = {{'||'}, {'&&'}, {'|'}, {'&'}, {'==', '~=', '<', '<=', '>', '>='}, {':'}, ...
    {'+', '-'}, {'*', '/', '\', '.*', './', '.\'}};
if lev > numel(levs)
    [e, k] = punary(T, k);
    return;
end
[e, k] = pbin(T, k, lev + 1);
ops = levs{lev};
if lev == 6
    % range a:b or a:b:c ((a:b:c):d for more)
    while isop(T, k, ':') && ~endsarg(T, k + 1)
        ln = T.ln(k);
        [b, k] = pbin(T, k + 1, lev + 1);
        if isop(T, k, ':') && ~endsarg(T, k + 1)
            [c, k] = pbin(T, k + 1, lev + 1);
            e = mk('range', ln, '', {e, b, c});
        else
            e = mk('range', ln, '', {e, b});
        end
    end
    return;
end
while strcmp(T.k{k}, 'op') && any(strcmp(T.s{k}, ops))
    op = T.s{k};
    ln = T.ln(k);
    [r, k] = pbin(T, k + 1, lev + 1);
    e = mk('binop', ln, op, {e, r});
end
end

function t = endsarg(T, k)
t = isop(T, k, ',') || isop(T, k, ')') || isop(T, k, '}');
end

function [e, k] = punary(T, k)
if isop(T, k, '-') || isop(T, k, '+') || isop(T, k, '~') || isop(T, k, '!')
    op = T.s{k};
    if strcmp(op, '!')
        perr(T, k, '! MATLAB islemi degil');
    end
    ln = T.ln(k);
    [x, k] = punary(T, k + 1);
    e = mk('unop', ln, op, {x});
    return;
end
[e, k] = ppower(T, k);
end

function [e, k] = ppower(T, k)
% ^ .^ ' .' at one level, left to right; the exponent may carry unary
% signs (2^-1), applied to the operand only
[e, k] = ppostfix(T, k);
while strcmp(T.k{k}, 'op')
    op = T.s{k};
    ln = T.ln(k);
    if strcmp(op, '^') || strcmp(op, '.^')
        k = k + 1;
        us = {};
        while isop(T, k, '-') || isop(T, k, '+') || isop(T, k, '~')
            us{end + 1} = T.s{k}; %#ok<AGROW>
            k = k + 1;
        end
        [r, k] = ppostfix(T, k);
        for i = numel(us):-1:1
            r = mk('unop', ln, us{i}, {r});
        end
        e = mk('binop', ln, op, {e, r});
    elseif strcmp(op, '''') || strcmp(op, '.''')
        e = mk('postfix', ln, op, {e});
        k = k + 1;
    else
        break;
    end
end
end

function [e, k] = ppostfix(T, k)
[e, k] = pprimary(T, k);
while strcmp(T.k{k}, 'op')
    ln = T.ln(k);
    if isop(T, k, '(') || isop(T, k, '{')
        if strcmp(T.s{k}, '(')
            close = ')';
            kind = '()';
        else
            close = '}';
            kind = '{}';
        end
        [args, k] = pargs(T, k + 1, close);
        e = mk('index', ln, kind, [{e}, args]);
    elseif isop(T, k, '.')
        if strcmp(T.k{k + 1}, 'id') || strcmp(T.k{k + 1}, 'kw')
            e = mk('field', ln, T.s{k + 1}, {e});
            k = k + 2;
        elseif isop(T, k + 1, '(')
            [x, k] = pexpr(T, k + 2);
            k = expect(T, k, ')');
            e = mk('dynfield', ln, '', {e, x});
        else
            perr(T, k + 1, 'alan adi bekleniyordu');
        end
    else
        break;
    end
end
end

function [args, k] = pargs(T, k, close)
args = {};
while true
    while strcmp(T.k{k}, 'nl')
        k = k + 1;
    end
    if isop(T, k, close)
        k = k + 1;
        return;
    end
    if isop(T, k, ':') && (isop(T, k + 1, ',') || isop(T, k + 1, close))
        args{end + 1} = mk('colon', T.ln(k), ':'); %#ok<AGROW>
        k = k + 1;
    else
        [a, k] = pexpr(T, k);
        args{end + 1} = a; %#ok<AGROW>
    end
    while strcmp(T.k{k}, 'nl')
        k = k + 1;
    end
    if isop(T, k, ',')
        k = k + 1;
    elseif ~isop(T, k, close)
        perr(T, k, sprintf('''%s'' ya da '','' bekleniyordu', close));
    end
end
end

function [e, k] = pprimary(T, k)
ln = T.ln(k);
switch T.k{k}
    case 'num'
        e = mk('num', ln, T.s{k});
        k = k + 1;
    case 'str'
        e = mk('str', ln, T.s{k});
        k = k + 1;
    case 'dstr'
        e = mk('dstr', ln, T.s{k});
        k = k + 1;
    case 'id'
        e = mk('id', ln, T.s{k});
        k = k + 1;
    case 'endi'
        e = mk('end', ln, 'end');
        k = k + 1;
    case 'op'
        switch T.s{k}
            case '('
                [x, k] = pexpr(T, k + 1);
                k = expect(T, k, ')');
                e = mk('paren', ln, '', {x});
            case '['
                [rows, k] = pmatrix(T, k + 1, ']');
                e = mk('matrix', ln, '', rows);
            case '{'
                [rows, k] = pmatrix(T, k + 1, '}');
                e = mk('cell', ln, '', rows);
            case '@'
                k = k + 1;
                if isop(T, k, '(')
                    k = k + 1;
                    v = {};
                    while ~isop(T, k, ')')
                        if isop(T, k, ',')
                            k = k + 1;
                        elseif strcmp(T.k{k}, 'id') || isop(T, k, '~')
                            v{end + 1} = T.s{k}; %#ok<AGROW>
                            k = k + 1;
                        else
                            perr(T, k, 'anonim fonksiyon parametresi bekleniyordu');
                        end
                    end
                    [b, k] = pexpr(T, k + 1);
                    e = mk('anon', ln, '', {b}, v);
                elseif strcmp(T.k{k}, 'id')
                    name = T.s{k};
                    k = k + 1;
                    while isop(T, k, '.') && strcmp(T.k{k + 1}, 'id')
                        name = [name, '.', T.s{k + 1}]; %#ok<AGROW>
                        k = k + 2;
                    end
                    e = mk('fhandle', ln, name);
                else
                    perr(T, k, 'fonksiyon tutamaci bekleniyordu');
                end
            otherwise
                perr(T, k, 'ifade bekleniyordu');
        end
    otherwise
        perr(T, k, 'ifade bekleniyordu');
end
end

function [rows, k] = pmatrix(T, k, close)
rows = {};
row = {};
rl = T.ln(k);
while true
    if isop(T, k, close)
        k = k + 1;
        break;
    end
    if strcmp(T.k{k}, 'eof')
        perr(T, k, sprintf('''%s'' bekleniyordu', close));
    end
    if isop(T, k, ',')
        k = k + 1;
    elseif isop(T, k, ';') || strcmp(T.k{k}, 'nl')
        if ~isempty(row)
            rows{end + 1} = mk('row', rl, '', row); %#ok<AGROW>
        end
        row = {};
        k = k + 1;
        rl = T.ln(k);
    else
        if isempty(row)
            rl = T.ln(k);
        end
        [x, k] = pexpr(T, k);
        row{end + 1} = x; %#ok<AGROW>
    end
end
if ~isempty(row)
    rows{end + 1} = mk('row', rl, '', row);
end
end

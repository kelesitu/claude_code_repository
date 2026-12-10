function A = ipc_scope(P)
%IPC_SCOPE  Variables, calls and constructs of a parsed file (Faz1).
%   A = ipc_scope(P), P from ipc_parse:
%     A.funcs  struct array, one per function (file order, nested ones
%              after their parent) and a leading 'betik' entry for script
%              statements: name, tur ('ana', 'yerel', 'ic ice', 'betik'),
%              ln, nin, nout, vars (cellstr), parent (index or 0),
%              varargin, varargout (logical)
%     A.ev     struct array of events: t ('cagri', 'yapi', 'op', 'alan'),
%              ln, s (function name / construct / operator / field name),
%              how (cagri: 'id', '()', '{}', '@', 'komut', 'metin';
%              alan: 'okuma', 'yazma'), nin (-1: comma list in the
%              arguments), nout, args (cell of argument descriptors), f
%              (index into A.funcs)
%
%   MATLAB's rule for names: an identifier is a variable in a function if
%   the function (or, for a nested function, an enclosing one) assigns it
%   anywhere (inputs, outputs, =, [..] =, for, catch, global,
%   persistent); otherwise it is a call. Anonymous function parameters
%   are variables in their body. Calls whose name is a local or nested
%   function of the file are calls too (A.local lists those names).

F = struct('name', {}, 'tur', {}, 'ln', {}, 'nin', {}, 'nout', {}, 'vars', {}, ...
    'parent', {}, 'varargin', {}, 'varargout', {}, 'node', {});
if ~isempty(P.script)
    F(end + 1) = struct('name', '', 'tur', 'betik', 'ln', 1, 'nin', 0, 'nout', 0, ...
        'vars', {assigned(P.script)}, 'parent', 0, 'varargin', false, 'varargout', false, ...
        'node', P.script);
end
for i = 1:numel(P.funcs)
    if isempty(P.script) && i == 1
        tur = 'ana';
    else
        tur = 'yerel';
    end
    F = addfun(F, P.funcs{i}, tur, 0);
end
A.local = unique({F(~strcmp({F.tur}, 'betik')).name});
ev = {};
for i = 1:numel(F)
    if strcmp(F(i).tur, 'betik')
        body = F(i).node;
    else
        body = F(i).node.a{1};
        if F(i).varargin
            ev{end + 1} = mkev('yapi', F(i).ln, 'varargin', i); %#ok<AGROW>
        end
        if F(i).varargout
            ev{end + 1} = mkev('yapi', F(i).ln, 'varargout', i); %#ok<AGROW>
        end
        if any(strcmp(F(i).node.v{2}, '~'))
            ev{end + 1} = mkev('yapi', F(i).ln, 'kullanilmayan giris (~)', i); %#ok<AGROW>
        end
        if ~strcmp(F(i).tur, 'ana')
            ev{end + 1} = mkev('yapi', F(i).ln, ['fonksiyon: ', F(i).tur], i); %#ok<AGROW>
        end
    end
    ev = [ev, wstmt(body, F(i).vars, i)]; %#ok<AGROW>
end
A.funcs = rmfield(F, 'node');
if isempty(ev)
    A.ev = struct('t', {}, 'ln', {}, 's', {}, 'how', {}, 'nin', {}, 'nout', {}, 'args', {}, 'f', {});
else
    A.ev = [ev{:}];
end
end

function F = addfun(F, f, tur, parent)
outs = f.v{1};
ins = f.v{2};
v = [outs, ins, assigned(f.a{1})];
if parent > 0
    v = [v, F(parent).vars];
end
F(end + 1) = struct('name', f.s, 'tur', tur, 'ln', f.ln, 'nin', numel(ins), ...
    'nout', numel(outs), 'vars', {unique(v(~strcmp(v, '~')))}, 'parent', parent, ...
    'varargin', any(strcmp(ins, 'varargin')), 'varargout', any(strcmp(outs, 'varargout')), ...
    'node', f);
me = numel(F);
for j = 2:numel(f.a)
    F = addfun(F, f.a{j}, 'ic ice', me);
end
end

function v = assigned(b)
% names a block assigns (not looking into nested functions)
v = {};
for i = 1:numel(b.a)
    s = b.a{i};
    switch s.k
        case 'assign'
            v{end + 1} = lhsroot(s.a{1}); %#ok<AGROW>
        case 'massign'
            for j = 1:numel(s.a) - 1
                if ~strcmp(s.a{j}.k, 'tilde')
                    v{end + 1} = lhsroot(s.a{j}); %#ok<AGROW>
                end
            end
        case {'for', 'parfor'}
            v = [v, {s.a{1}.s}, assigned(s.a{3})]; %#ok<AGROW>
        case 'while'
            v = [v, assigned(s.a{2})]; %#ok<AGROW>
        case 'if'
            for j = 1:numel(s.a)
                if strcmp(s.a{j}.k, 'block')
                    v = [v, assigned(s.a{j})]; %#ok<AGROW>
                end
            end
        case 'switch'
            for j = 2:numel(s.a)
                v = [v, assigned(s.a{j}.a{end})]; %#ok<AGROW>
            end
        case 'try'
            v = [v, assigned(s.a{1}), assigned(s.a{2})]; %#ok<AGROW>
            if ~isempty(s.s)
                v{end + 1} = s.s; %#ok<AGROW>
            end
        case {'global', 'persistent'}
            v = [v, s.v]; %#ok<AGROW>
    end
end
end

function r = lhsroot(e)
while ~strcmp(e.k, 'id')
    e = e.a{1};
end
r = e.s;
end

function e = mkev(t, ln, s, f, how, nin, nout, args)
if nargin < 5
    how = '';
end
if nargin < 6
    nin = 0;
end
if nargin < 7
    nout = 0;
end
if nargin < 8
    args = {};
end
e = struct('t', t, 'ln', ln, 's', s, 'how', how, 'nin', nin, 'nout', nout, 'args', {args}, 'f', f);
end

% ----------------------------------------------------------- statements

function ev = wstmt(b, V, f)
ev = {};
for i = 1:numel(b.a)
    s = b.a{i};
    ln = s.ln;
    switch s.k
        case 'expr'
            ev = [ev, wexpr(s.a{1}, V, f, 0)]; %#ok<AGROW>
            if strcmp(s.s, 'p')
                if iscallexpr(s.a{1}, V)
                    w = 'noktali virgulsuz cagri (sonuc yazilabilir)';
                else
                    w = 'ekrana yazan ifade (; yok)';
                end
                ev{end + 1} = mkev('yapi', ln, w, f); %#ok<AGROW>
            end
        case 'assign'
            ev = [ev, wlhs(s.a{1}, V, f)]; %#ok<AGROW>
            r = s.a{2};
            if ~strcmp(s.a{1}.k, 'id') && strcmp(r.k, 'matrix') && isempty(r.a)
                ev{end + 1} = mkev('yapi', ln, 'silme (x(i) = [])', f); %#ok<AGROW>
            end
            ev = [ev, wexpr(r, V, f, 1)]; %#ok<AGROW>
            if strcmp(s.s, 'p')
                ev{end + 1} = mkev('yapi', ln, 'ekrana yazan atama (; yok)', f); %#ok<AGROW>
            end
        case 'massign'
            n = numel(s.a) - 1;
            ev{end + 1} = mkev('yapi', ln, 'coklu atama [a, b] =', f); %#ok<AGROW>
            for j = 1:n
                if strcmp(s.a{j}.k, 'tilde')
                    ev{end + 1} = mkev('yapi', ln, 'yok sayilan cikis (~)', f); %#ok<AGROW>
                else
                    ev = [ev, wlhs(s.a{j}, V, f)]; %#ok<AGROW>
                end
            end
            r = s.a{end};
            if strcmp(r.k, 'index') && strcmp(r.a{1}.k, 'id') && any(strcmp(r.a{1}.s, V))
                ev{end + 1} = mkev('yapi', ln, 'virgul listesinden coklu atama', f); %#ok<AGROW>
            end
            ev = [ev, wexpr(r, V, f, n)]; %#ok<AGROW>
            if strcmp(s.s, 'p')
                ev{end + 1} = mkev('yapi', ln, 'ekrana yazan atama (; yok)', f); %#ok<AGROW>
            end
        case 'if'
            ev{end + 1} = mkev('yapi', ln, 'if', f); %#ok<AGROW>
            m = numel(s.a);
            for j = 1:2:m - 1
                if j > 1
                    ev{end + 1} = mkev('yapi', s.a{j}.ln, 'elseif', f); %#ok<AGROW>
                end
                ev = [ev, wexpr(s.a{j}, V, f, 1), wstmt(s.a{j + 1}, V, f)]; %#ok<AGROW>
            end
            if mod(m, 2) == 1
                ev{end + 1} = mkev('yapi', s.a{m}.ln, 'else', f); %#ok<AGROW>
                ev = [ev, wstmt(s.a{m}, V, f)]; %#ok<AGROW>
            end
        case {'for', 'parfor'}
            if strcmp(s.a{2}.k, 'range')
                ev{end + 1} = mkev('yapi', ln, [s.k, ' (aralik)'], f); %#ok<AGROW>
            else
                ev{end + 1} = mkev('yapi', ln, [s.k, ' (dizinin sutunlari)'], f); %#ok<AGROW>
            end
            ev = [ev, wexpr(s.a{2}, V, f, 1), wstmt(s.a{3}, V, f)]; %#ok<AGROW>
        case 'while'
            ev{end + 1} = mkev('yapi', ln, 'while', f); %#ok<AGROW>
            ev = [ev, wexpr(s.a{1}, V, f, 1), wstmt(s.a{2}, V, f)]; %#ok<AGROW>
        case 'switch'
            ev{end + 1} = mkev('yapi', ln, 'switch', f); %#ok<AGROW>
            ev = [ev, wexpr(s.a{1}, V, f, 1)]; %#ok<AGROW>
            for j = 2:numel(s.a)
                c = s.a{j};
                if strcmp(c.k, 'case')
                    switch c.a{1}.k
                        case {'str', 'dstr'}
                            w = 'case metin';
                        case 'num'
                            w = 'case sayi';
                        case 'cell'
                            w = 'case {hucre}';
                        otherwise
                            w = 'case ifade';
                    end
                    ev{end + 1} = mkev('yapi', c.ln, w, f); %#ok<AGROW>
                    ev = [ev, wexpr(c.a{1}, V, f, 1)]; %#ok<AGROW>
                else
                    ev{end + 1} = mkev('yapi', c.ln, 'otherwise', f); %#ok<AGROW>
                end
                ev = [ev, wstmt(c.a{end}, V, f)]; %#ok<AGROW>
            end
        case 'try'
            ev{end + 1} = mkev('yapi', ln, 'try/catch', f); %#ok<AGROW>
            if ~isempty(s.s)
                ev{end + 1} = mkev('yapi', ln, 'catch degiskeni (MException)', f); %#ok<AGROW>
            end
            ev = [ev, wstmt(s.a{1}, V, f), wstmt(s.a{2}, V, f)]; %#ok<AGROW>
        case {'break', 'continue', 'return'}
            ev{end + 1} = mkev('yapi', ln, s.k, f); %#ok<AGROW>
        case {'global', 'persistent'}
            ev{end + 1} = mkev('yapi', ln, s.k, f); %#ok<AGROW>
        case 'cmd'
            ev{end + 1} = mkev('yapi', ln, 'komut sozdizimi', f); %#ok<AGROW>
            ev{end + 1} = mkev('cagri', ln, s.v{1}, f, 'komut', numel(s.v) - 1, 0, ...
                cellfun(@(x) strdesc(x, 'str'), s.v(2:end), 'UniformOutput', false)); %#ok<AGROW>
    end
end
end

function t = iscallexpr(e, V)
% a function call (not a variable, not an operator expression)
if strcmp(e.k, 'index')
    e = e.a{1};
end
[~, isdot] = dotted(e, V);
t = isdot || (strcmp(e.k, 'id') && ~any(strcmp(e.s, V)));
end

function t = isvarref(e, V)
while any(strcmp(e.k, {'index', 'field', 'dynfield'}))
    e = e.a{1};
end
t = strcmp(e.k, 'id') && any(strcmp(e.s, V));
end

function ev = wlhs(e, V, f)
% left side of an assignment: the root is a variable; indices are read
ev = {};
ln = e.ln;
switch e.k
    case 'id'
        ev{end + 1} = mkev('yapi', ln, 'atama', f);
    case 'index'
        if strcmp(e.s, '()')
            w = 'dizinli atama x(i) =';
        else
            w = 'hucre atama c{i} =';
        end
        ev{end + 1} = mkev('yapi', ln, w, f);
        ev = [ev, wlhsbase(e.a{1}, V, f), wargs(e.a(2:end), V, f)];
    case 'field'
        ev{end + 1} = mkev('yapi', ln, 'alan atama s.f =', f);
        ev{end + 1} = mkev('alan', ln, e.s, f, 'yazma');
        ev = [ev, wlhsbase(e.a{1}, V, f)];
    case 'dynfield'
        ev{end + 1} = mkev('yapi', ln, 'dinamik alan atama s.(f) =', f);
        ev = [ev, wlhsbase(e.a{1}, V, f), wexpr(e.a{2}, V, f, 1)];
end
end

function ev = wlhsbase(e, V, f)
ev = {};
switch e.k
    case 'id'
    case 'index'
        ev = [wlhsbase(e.a{1}, V, f), wargs(e.a(2:end), V, f)];
        ev{end + 1} = mkev('yapi', e.ln, 'zincirli dizin (sol taraf)', f);
    case 'field'
        ev = wlhsbase(e.a{1}, V, f);
        ev{end + 1} = mkev('alan', e.ln, e.s, f, 'yazma');
    case 'dynfield'
        ev = [wlhsbase(e.a{1}, V, f), wexpr(e.a{2}, V, f, 1)];
        ev{end + 1} = mkev('yapi', e.ln, 'dinamik alan (sol taraf)', f);
end
end

% ---------------------------------------------------------- expressions

function ev = wargs(args, V, f)
ev = {};
for i = 1:numel(args)
    a = args{i};
    if strcmp(a.k, 'colon')
        ev{end + 1} = mkev('yapi', a.ln, ': (dizinde tum eleman)', f); %#ok<AGROW>
    else
        ev = [ev, wexpr(a, V, f, 1)]; %#ok<AGROW>
    end
end
end

function [name, ok] = dotted(e, V)
% pkg.fn / obj.method chain on a non-variable identifier
name = '';
ok = false;
parts = {};
while strcmp(e.k, 'field')
    parts = [{e.s}, parts]; %#ok<AGROW>
    e = e.a{1};
end
if strcmp(e.k, 'id') && ~any(strcmp(e.s, V)) && ~isempty(parts)
    name = strjoin([{e.s}, parts], '.');
    ok = true;
end
end

function ev = wexpr(e, V, f, nout)
ev = {};
ln = e.ln;
switch e.k
    case 'id'
        if ~any(strcmp(e.s, V))
            ev{end + 1} = mkev('cagri', ln, e.s, f, 'id', 0, nout);
        end
    case 'index'
        b = e.a{1};
        args = e.a(2:end);
        [dn, isdot] = dotted(b, V);
        if (strcmp(b.k, 'id') && ~any(strcmp(b.s, V))) || isdot
            if isdot
                name = dn;
            else
                name = b.s;
            end
            nin = numel(args);
            if any(cellfun(@(x) iscslist(x, V), args))
                nin = -1;
            end
            d = cellfun(@(x) argdesc(x, V), args, 'UniformOutput', false);
            ev{end + 1} = mkev('cagri', ln, name, f, e.s, nin, nout, d);
            if strcmp(e.s, '{}')
                ev{end + 1} = mkev('yapi', ln, 'fonksiyon sonucuna {} (gecersiz?)', f);
            end
            % function names given as text: feval('f', ...), cellfun('isempty', ...)
            if any(strcmp(name, {'feval', 'cellfun', 'arrayfun', 'str2func', 'func2str', ...
                    'eval', 'evalin', 'evalc', 'assignin', 'builtin'}))
                ev{end + 1} = mkev('yapi', ln, ['dinamik: ', name], f);
                if ~isempty(args) && any(strcmp(args{1}.k, {'str', 'dstr'})) && ...
                        any(strcmp(name, {'feval', 'cellfun', 'arrayfun', 'str2func', 'builtin'}))
                    ev{end + 1} = mkev('cagri', ln, args{1}.s, f, 'metin', -1, 1);
                end
            end
            ev = [ev, wargs(args, V, f)];
        else
            if strcmp(b.k, 'id')
                if strcmp(e.s, '()')
                    ev{end + 1} = mkev('yapi', ln, 'dizin x(i)', f);
                else
                    ev{end + 1} = mkev('yapi', ln, 'hucre dizin c{i}', f);
                end
                ev{end + 1} = mkev('yapi', ln, sprintf('dizin boyutu %d', min(numel(args), 3)), f);
            else
                ev{end + 1} = mkev('yapi', ln, ['zincirli dizin ', e.s], f);
                ev = [ev, wexpr(b, V, f, 1)];
            end
            ev = [ev, wargs(args, V, f)];
        end
    case 'field'
        [dn, isdot] = dotted(e, V);
        if isdot
            ev{end + 1} = mkev('cagri', ln, dn, f, 'id', 0, nout);
        else
            ev{end + 1} = mkev('alan', ln, e.s, f, 'okuma');
            ev = [ev, wexpr(e.a{1}, V, f, 1)];
        end
    case 'dynfield'
        ev{end + 1} = mkev('yapi', ln, 'dinamik alan s.(f)', f);
        ev = [ev, wexpr(e.a{1}, V, f, 1), wexpr(e.a{2}, V, f, 1)];
    case 'binop'
        ev{end + 1} = mkev('op', ln, e.s, f);
        ev = [ev, wexpr(e.a{1}, V, f, 1), wexpr(e.a{2}, V, f, 1)];
    case 'unop'
        ev{end + 1} = mkev('op', ln, ['tekli ', e.s], f);
        ev = [ev, wexpr(e.a{1}, V, f, 1)];
    case 'postfix'
        ev{end + 1} = mkev('op', ln, e.s, f);
        ev = [ev, wexpr(e.a{1}, V, f, 1)];
    case 'range'
        if numel(e.a) == 3
            ev{end + 1} = mkev('op', ln, 'a:b:c', f);
        else
            ev{end + 1} = mkev('op', ln, 'a:b', f);
        end
        for i = 1:numel(e.a)
            ev = [ev, wexpr(e.a{i}, V, f, 1)]; %#ok<AGROW>
        end
    case {'matrix', 'cell'}
        if strcmp(e.k, 'matrix')
            w = 'matris [ ]';
        else
            w = 'hucre dizisi { }';
        end
        if isempty(e.a)
            w = [w, ' bos'];
        elseif numel(e.a) > 1
            w = [w, ' cok satirli'];
        end
        ev{end + 1} = mkev('yapi', ln, w, f);
        for r = 1:numel(e.a)
            row = e.a{r}.a;
            for i = 1:numel(row)
                if iscslist(row{i}, V)
                    ev{end + 1} = mkev('yapi', ln, 'virgul listesi birlestirme [c{:}]', f); %#ok<AGROW>
                end
                ev = [ev, wexpr(row{i}, V, f, 1)]; %#ok<AGROW>
            end
        end
    case 'num'
        t = 'sayi';
        if ~isempty(regexp(e.s, '[ijIJ]$', 'once'))
            t = 'sanal sayi (2i)';
        elseif ~isempty(regexp(e.s, '^0[xX]', 'once'))
            t = 'onaltilik sayi (0x)';
        end
        ev{end + 1} = mkev('yapi', ln, t, f);
    case 'str'
        ev{end + 1} = mkev('yapi', ln, 'metin ''...'' (char)', f);
    case 'dstr'
        ev{end + 1} = mkev('yapi', ln, 'metin "..." (string)', f);
    case 'end'
        ev{end + 1} = mkev('yapi', ln, 'end (dizinde)', f);
    case 'colon'
        ev{end + 1} = mkev('yapi', ln, ': (dizinde tum eleman)', f);
    case 'paren'
        ev = wexpr(e.a{1}, V, f, nout);
    case 'fhandle'
        ev{end + 1} = mkev('yapi', ln, 'fonksiyon tutamaci @f', f);
        ev{end + 1} = mkev('cagri', ln, e.s, f, '@', -1, -1);
    case 'anon'
        ev{end + 1} = mkev('yapi', ln, 'anonim fonksiyon @(x)', f);
        bv = [V, e.v];
        cap = setdiff(intersect(V, idnames(e.a{1})), e.v);
        if ~isempty(cap)
            ev{end + 1} = mkev('yapi', ln, 'anonim fonksiyon degisken yakalar', f);
        end
        ev = [ev, wexpr(e.a{1}, bv, f, 1)];
end
end

function n = idnames(e)
% identifiers in an expression
n = {};
if strcmp(e.k, 'id')
    n = {e.s};
    return;
end
for i = 1:numel(e.a)
    n = [n, idnames(e.a{i})]; %#ok<AGROW>
end
end

function t = iscslist(e, V)
% c{...} or s(...).f on a variable: a comma-separated list
t = false;
if strcmp(e.k, 'index') && strcmp(e.s, '{}')
    t = isvarref(e, V);
end
end

function d = argdesc(a, V)
% argument descriptor without user data: option words, small integers,
% [] {} : end, handles, else 'ifade'
switch a.k
    case {'str', 'dstr'}
        d = strdesc(a.s, a.k);
    case 'num'
        d = numdesc(a.s);
    case 'unop'
        if strcmp(a.s, '-') && strcmp(a.a{1}.k, 'num')
            d = numdesc(a.a{1}.s);
            if ~strcmp(d, 'sayi')
                d = ['-', d];
            end
        else
            d = 'ifade';
        end
    case 'matrix'
        if isempty(a.a)
            d = '[]';
        else
            d = 'ifade';
        end
    case 'cell'
        if isempty(a.a)
            d = '{}';
        else
            d = 'ifade';
        end
    case 'colon'
        d = ':';
    case 'end'
        d = 'end';
    case 'fhandle'
        d = '@f';
    case 'anon'
        d = '@(..)';
    otherwise
        if iscslist(a, V)
            d = 'c{:}';
        else
            d = 'ifade';
        end
end
end

function d = numdesc(s)
if ~isempty(regexp(s, '^\d+$', 'once')) && str2double(s) <= 10
    d = s;
else
    d = 'sayi';
end
end

function d = strdesc(s, k)
q = '''';
if strcmp(k, 'dstr')
    q = '"';
end
if ipc_kelime(s)
    d = [q, s, q];
else
    d = [q, '<metin>', q];
end
end

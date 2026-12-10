function test_ipc_parse(nfuzz)
%TEST_IPC_PARSE  Tests of the Faz1 lexer/parser (ipc_lex, ipc_parse).
%   octave-cli -q --eval "addpath('tests/m'); test_ipc_parse"  (repo root)
%   or in MATLAB from the repository root. nfuzz: random expressions
%   compared against eval (default 1500).
%   1. snippets with their exact parsed form (ipc_unparse);
%   2. random expressions: eval of the text and of the parsed, fully
%      parenthesized form must agree (MATLAB precedence and whitespace
%      rules in [] are those of the interpreter running the test);
%   3. every .m file of the repository: parse, unparse, parse again: the
%      same text (fixpoint).

if nargin < 1
    nfuzz = 1500;
end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root, 'matlab', 'faz1'));
nf = 0;
nl = newline;
C = {
    'x = [1 -2 a'' b'' (3) - 4 +5];', 'x = [1, (-2), (a''), (b''), ((3) - 4), (+5)];'
    'y = a''*b.'';', 'y = ((a'') * (b.''));'
    'z = -2^-2^2;', 'z = (-((2 ^ (-2)) ^ 2));'
    'w = 2^3'';', 'w = ((2 ^ 3)'');'
    'c = {@(x) x+1, 2 3};', 'c = {(@(x) (x + 1)), 2, 3};'
    'v = x(end, [1 end]) + c{end};', 'v = (x(end, [1, end]) + c{end});'
    ['hold on' nl 'format long g'], ['hold ''on''' nl 'format ''long'' ''g''']
    's.a(2).b{3} = 1; s.(f) = 2;', ['s.a(2).b{3} = 1;' nl 's.(f) = 2;']
    '[a, ~, b] = deal(1, 2, 3);', '[a, ~, b] = deal(1, 2, 3);'
    '[a b] = size(M)', '[a, b] = size(M)'
    'if x, y, end', ['if x' nl '    y' nl 'end']
    ['if a' nl 'b = 1;' nl 'elseif c' nl 'b = 2;' nl 'else' nl 'b = 3;' nl 'end'], ...
    ['if a' nl '    b = 1;' nl 'elseif c' nl '    b = 2;' nl 'else' nl '    b = 3;' nl 'end']
    'for k = 1:n, s = s + k; end', ['for k = (1:n)' nl '    s = (s + k);' nl 'end']
    'for (k = v''), end', ['for k = (v'')' nl 'end']
    ['switch m' nl 'case {''a'',''b''}' nl 'r = 1;' nl 'otherwise' nl 'r = 2;' nl 'end'], ...
    ['switch m' nl '    case {''a'', ''b''}' nl '        r = 1;' nl '    otherwise' nl ...
    '        r = 2;' nl 'end']
    ['try' nl 'x = f(1);' nl 'catch err' nl 'x = 0;' nl 'end'], ...
    ['try' nl '    x = f(1);' nl 'catch err' nl '    x = 0;' nl 'end']
    ['while k < 3 && ~done' nl 'k = k + 1;' nl 'if k > 2, break; end' nl 'end'], ...
    ['while ((k < 3) && (~done))' nl '    k = (k + 1);' nl '    if (k > 2)' nl ...
    '        break;' nl '    end' nl 'end']
    ['A = [1 2 ... yorum' nl ' 3];'], 'A = [1, 2, 3];'
    ['A = [1 2' nl '3 4];'], 'A = [1, 2; 3, 4];'
    ['% yorum' nl '%{' nl 'blok = 1' nl '%}' nl 'q = 1; % son'], 'q = 1;'
    'x = 1:2:10;', 'x = (1:2:10);'
    'y = x(:)'';', 'y = (x(:)'');'
    'q = ~isempty(a) && b > 0 || c;', 'q = (((~isempty(a)) && (b > 0)) || c);'
    'f = @sin; g = @pkg.fn;', ['f = @sin;' nl 'g = @pkg.fn;']
    'x = 3', 'x = 3'
    'a = 1; a -1', ['a = 1;' nl '(a - 1)']
    'disp -1', 'disp ''-1'''
    'x = "dq ""q""";', 'x = "dq ""q""";'
    'x = ''it''''s'';', 'x = ''it''''s'';'
    'x = .5e-3 + 0x1F + 2i;', 'x = ((.5e-3 + 0x1F) + 2i);'
    'x = a.''; y = [a.'' b''];', ['x = (a.'');' nl 'y = [(a.''), (b'')];']
    'x = c{:}; y = [c{:}];', ['x = c{:};' nl 'y = [c{:}];']
    'm = M(2, :); n = M(:, end-1);', ['m = M(2, :);' nl 'n = M(:, (end - 1));']
    'x = -a''; y = ~a == b;', ['x = (-(a''));' nl 'y = ((~a) == b);']
    'x = a(1).b(2,3).c;', 'x = a(1).b(2, 3).c;'
    'x(2, :) = [];', 'x(2, :) = [];'
    'x = {};', 'x = {};'
    'x = [a, ];', 'x = [a];'
    'h = @(x, y) x.^2 + y;', 'h = (@(x, y) ((x .^ 2) + y));'
    'x = f(@(t) t, 2);', 'x = f((@(t) t), 2);'
    'global G1 G2', 'global G1 G2'
    ['function y = f(x)' nl 'y = g(x);' nl 'function z = g(x)' nl 'z = 2*x;'], ...
    ['function [y] = f(x)' nl '    y = g(x);' nl 'end' nl 'function [z] = g(x)' nl ...
    '    z = (2 * x);' nl 'end']
    ['function [a, b] = f(x, ~)' nl 'a = 1; b = h(2);' nl 'function r = h(t)' nl ...
    'r = a + t;' nl 'end' nl 'end'], ...
    ['function [a, b] = f(x, ~)' nl '    a = 1;' nl '    b = h(2);' nl ...
    '    function [r] = h(t)' nl '        r = (a + t);' nl '    end' nl 'end']
    ['function f' nl 'disp(1)'], ['function f()' nl '    disp(1)' nl 'end']
    'x = 1; % yorum ''tirnak''', 'x = 1;'
    'x = [1 2]''; y = {1 ''a''};', ['x = ([1, 2]'');' nl 'y = {1, ''a''};']
    'x = [-1 +2 - 3];', 'x = [(-1), ((+2) - 3)];'
    'x = [a(1) (2)];', 'x = [a(1), (2)];'
    'x = a {1};', 'x = a{1};'
    'x = [a {1}];', 'x = [a, {1}];'
    'x = 1e3 * 2.5d-1;', 'x = (1e3 * 2.5d-1);'
    };
for i = 1:size(C, 1)
    try
        got = ipc_unparse(ipc_parse(C{i, 1}));
    catch err
        got = ['HATA: ', err.message];
    end
    if ~strcmp(got, C{i, 2})
        nf = nf + 1;
        fprintf('FAIL ornek %d\n  kaynak: %s\n  beklenen: %s\n  gelen:    %s\n', i, ...
            strrep(C{i, 1}, nl, '\n'), strrep(C{i, 2}, nl, '\n'), strrep(got, nl, '\n'));
    end
end
fprintf('1. ornekler: %d, FAIL %d\n', size(C, 1), nf);

% errors
E = {'x = [1 2', 'ipc:lex'; 'x = (1))', 'ipc:lex'; 'classdef A', 'ipc:parse'; ...
    'if x', 'ipc:parse'; 'x = 1 +', 'ipc:parse'; 'x = ''abc', 'ipc:lex'};
ne = 0;
for i = 1:size(E, 1)
    try
        ipc_parse(E{i, 1});
        id = '';
    catch err
        id = err.identifier;
    end
    if ~strcmp(id, E{i, 2})
        ne = ne + 1;
        fprintf('FAIL hata %d: %s (beklenen %s, gelen %s)\n', i, E{i, 1}, E{i, 2}, id);
    end
end
fprintf('   hata durumlari: %d, FAIL %d\n', size(E, 1), ne);
nf = nf + ne;

% 2. random expressions against eval
rand('seed', 7); %#ok<RAND>
a = 3; b = 2; M = [1 2; 3 4]; v = [1 2 3]; %#ok<NASGU>
nt = 0;
nb = 0;
ws = warning('off', 'all');
for it = 1:nfuzz
    s = genexpr(4);
    if ~isempty(strfind(s, '--')) || ~isempty(strfind(s, '++')) %#ok<STREMP>
        continue;     % Octave's -- / ++ operators
    end
    try
        r1 = eval(s);
    catch
        continue;
    end
    nt = nt + 1;
    try
        P = ipc_parse(['x = ', s, ';']);
        u = ipc_unparse(P.script.a{1}.a{2});
        r2 = eval(u);
        ok = isequaln(r1, r2) && strcmp(class(r1), class(r2));
    catch
        ok = false;
        u = '(hata)';
    end
    if ~ok
        nb = nb + 1;
        if nb <= 10
            fprintf('FAIL ifade: %s\n   -> %s\n', s, u);
        end
    end
end
warning(ws);
fprintf('2. rastgele ifadeler: %d, FAIL %d\n', nt, nb);
nf = nf + nb;

% 3. repository files: parse -> unparse -> parse fixpoint
fs = mfiles(fullfile(root, 'matlab'));
fs = [fs, mfiles(fullfile(root, 'tests', 'm'))];
nr = 0;
nlines = 0;
for i = 1:numel(fs)
    src = fileread(fs{i});
    try
        P = ipc_parse(src);
        nlines = nlines + P.nlines;
        t1 = ipc_unparse(P);
        t2 = ipc_unparse(ipc_parse(t1));
        ok = strcmp(t1, t2);
        msg = 'sabit nokta degil';
    catch err
        ok = false;
        msg = err.message;
    end
    if ~ok
        nr = nr + 1;
        fprintf('FAIL dosya %s: %s\n', fs{i}(numel(root) + 2:end), msg);
    end
end
fprintf('3. depo dosyalari: %d (%d satir), FAIL %d\n', numel(fs), nlines, nr);
nf = nf + nr;
if nf > 0
    error('test_ipc_parse: %d FAIL', nf);
end
fprintf('test_ipc_parse: tamam\n');
end

function s = genexpr(d)
ops = {'+', '-', '*', '.*', '/', './', '\', '.\', '^', '.^', '==', '~=', '<', '<=', '>', ...
    '>=', '&', '|', ':'};
atoms = {'a', 'b', 'M', 'v', '2', '3', '0.5', '1e-1', '2i', '(1)', '[1 2]', '[a -b]', ...
    '[a - b]', '[M'' M'']', '[1;2]', '{3}{1}', 'v(end)', 'M(1,:)', 'M(:)''', 'v(2:end)'};
r = rand;
if d <= 0 || r < 0.25
    s = atoms{randi(numel(atoms))};
    if rand < 0.2
        s = [s, ''''];
    end
    if rand < 0.1
        s = [s, '.'''];
    end
    return;
end
if r < 0.4
    u = {'-', '+', '~'};
    s = [u{randi(3)}, genexpr(d - 1)];
elseif r < 0.5
    s = ['(', genexpr(d - 1), ')'];
elseif r < 0.55
    s = ['[', genexpr(d - 1), ' ', genexpr(d - 1), ']'];
else
    o = ops{randi(numel(ops))};
    sp = {'', ' '};
    s = [genexpr(d - 1), sp{randi(2)}, o, sp{randi(2)}, genexpr(d - 1)];
    if any(strcmp(o, {'^', '.^'})) && rand < 0.3
        s = [genexpr(d - 1), o, '-', genexpr(0)];
    end
end
end

function fs = mfiles(d)
fs = {};
L = dir(d);
for i = 1:numel(L)
    if L(i).name(1) == '.'
        continue;
    end
    p = fullfile(d, L(i).name);
    if L(i).isdir
        fs = [fs, mfiles(p)]; %#ok<AGROW>
    elseif numel(L(i).name) > 2 && strcmp(L(i).name(end - 1:end), '.m')
        fs{end + 1} = p; %#ok<AGROW>
    end
end
end

function s = ipc_unparse(n, ind)
%IPC_UNPARSE  MATLAB text of an ipc_parse node (tests and diagnostics).
%   s = ipc_unparse(node) gives an expression fully parenthesized and a
%   statement/block/function as lines (cell of char rows joined by
%   newline). Parsing the text again gives the same tree.

if nargin < 2
    ind = '';
end
if isfield(n, 'funcs')
    % a whole file (ipc_parse result)
    L = {};
    if ~isempty(n.script)
        L{end + 1} = ipc_unparse(n.script);
    end
    for i = 1:numel(n.funcs)
        L{end + 1} = ipc_unparse(n.funcs{i}); %#ok<AGROW>
    end
    s = joinl(L);
    return;
end
switch n.k
    case 'num'
        s = n.s;
    case 'str'
        s = ['''', strrep(n.s, '''', ''''''), ''''];
    case 'dstr'
        s = ['"', strrep(n.s, '"', '""'), '"'];
    case {'id', 'end'}
        s = n.s;
    case 'colon'
        s = ':';
    case 'tilde'
        s = '~';
    case 'binop'
        s = ['(', ipc_unparse(n.a{1}), ' ', n.s, ' ', ipc_unparse(n.a{2}), ')'];
    case 'unop'
        s = ['(', n.s, ipc_unparse(n.a{1}), ')'];
    case 'postfix'
        s = ['(', ipc_unparse(n.a{1}), n.s, ')'];
    case 'range'
        p = cellfun(@ipc_unparse, n.a, 'UniformOutput', false);
        s = ['(', strjoin(p, ':'), ')'];
    case 'index'
        p = cellfun(@ipc_unparse, n.a(2:end), 'UniformOutput', false);
        s = [ipc_unparse(n.a{1}), n.s(1), strjoin(p, ', '), n.s(2)];
    case 'field'
        s = [ipc_unparse(n.a{1}), '.', n.s];
    case 'dynfield'
        s = [ipc_unparse(n.a{1}), '.(', ipc_unparse(n.a{2}), ')'];
    case {'matrix', 'cell'}
        r = cell(1, numel(n.a));
        for i = 1:numel(n.a)
            r{i} = strjoin(cellfun(@ipc_unparse, n.a{i}.a, 'UniformOutput', false), ', ');
        end
        b = '[]';
        if strcmp(n.k, 'cell')
            b = '{}';
        end
        s = [b(1), strjoin(r, '; '), b(2)];
    case 'paren'
        s = ipc_unparse(n.a{1});
        if ~any(strcmp(n.a{1}.k, {'binop', 'unop', 'postfix', 'range', 'anon'}))
            s = ['(', s, ')'];
        end
    case 'fhandle'
        s = ['@', n.s];
    case 'anon'
        s = ['(@(', strjoin(n.v, ', '), ') ', ipc_unparse(n.a{1}), ')'];
    % ------------------------------------------------------ statements
    case 'block'
        L = cell(1, numel(n.a));
        for i = 1:numel(n.a)
            L{i} = ipc_unparse(n.a{i}, ind);
        end
        s = strjoin(L, newline);
    case 'expr'
        s = [ind, ipc_unparse(n.a{1}), semi(n)];
    case 'assign'
        s = [ind, ipc_unparse(n.a{1}), ' = ', ipc_unparse(n.a{2}), semi(n)];
    case 'massign'
        p = cellfun(@ipc_unparse, n.a(1:end - 1), 'UniformOutput', false);
        s = [ind, '[', strjoin(p, ', '), '] = ', ipc_unparse(n.a{end}), semi(n)];
    case 'if'
        L = {};
        m = numel(n.a);
        for i = 1:2:m - 1
            if i == 1
                L{end + 1} = [ind, 'if ', ipc_unparse(n.a{i})]; %#ok<AGROW>
            else
                L{end + 1} = [ind, 'elseif ', ipc_unparse(n.a{i})]; %#ok<AGROW>
            end
            L{end + 1} = ipc_unparse(n.a{i + 1}, [ind, '    ']); %#ok<AGROW>
        end
        if mod(m, 2) == 1
            L{end + 1} = [ind, 'else'];
            L{end + 1} = ipc_unparse(n.a{m}, [ind, '    ']);
        end
        L{end + 1} = [ind, 'end'];
        s = joinl(L);
    case {'for', 'parfor'}
        s = joinl({[ind, n.k, ' ', n.a{1}.s, ' = ', ipc_unparse(n.a{2})], ...
            ipc_unparse(n.a{3}, [ind, '    ']), [ind, 'end']});
    case 'while'
        s = joinl({[ind, 'while ', ipc_unparse(n.a{1})], ipc_unparse(n.a{2}, [ind, '    ']), ...
            [ind, 'end']});
    case 'switch'
        L = {[ind, 'switch ', ipc_unparse(n.a{1})]};
        for i = 2:numel(n.a)
            c = n.a{i};
            if strcmp(c.k, 'case')
                L{end + 1} = [ind, '    case ', ipc_unparse(c.a{1})]; %#ok<AGROW>
                L{end + 1} = ipc_unparse(c.a{2}, [ind, '        ']); %#ok<AGROW>
            else
                L{end + 1} = [ind, '    otherwise']; %#ok<AGROW>
                L{end + 1} = ipc_unparse(c.a{1}, [ind, '        ']); %#ok<AGROW>
            end
        end
        L{end + 1} = [ind, 'end'];
        s = joinl(L);
    case 'try'
        L = {[ind, 'try'], ipc_unparse(n.a{1}, [ind, '    '])};
        L{end + 1} = strtrim([ind, 'catch ', n.s]);
        L{end + 1} = ipc_unparse(n.a{2}, [ind, '    ']);
        L{end + 1} = [ind, 'end'];
        s = joinl(L);
    case {'break', 'continue', 'return'}
        s = [ind, n.k, semi(n)];
    case {'global', 'persistent'}
        s = [ind, n.k, ' ', strjoin(n.v, ' ')];
    case 'cmd'
        q = cellfun(@(x) ['''', strrep(x, '''', ''''''), ''''], n.v(2:end), 'UniformOutput', false);
        s = [ind, n.v{1}, ' ', strjoin(q, ' '), semi(n)];
    case 'function'
        o = n.v{1};
        if isempty(o)
            h = '';
        else
            h = ['[', strjoin(o, ', '), '] = '];
        end
        L = {[ind, 'function ', h, n.s, '(', strjoin(n.v{2}, ', '), ')'], ...
            ipc_unparse(n.a{1}, [ind, '    '])};
        for i = 2:numel(n.a)
            L{end + 1} = ipc_unparse(n.a{i}, [ind, '    ']); %#ok<AGROW>
        end
        L{end + 1} = [ind, 'end'];
        s = joinl(L);
    otherwise
        error('ipc:unparse', 'bilinmeyen dugum %s', n.k);
end
end

function t = semi(n)
if strcmp(n.s, 'p')
    t = '';
else
    t = ';';
end
end

function s = joinl(L)
L = L(~cellfun(@isempty, L));
s = strjoin(L, newline);
end

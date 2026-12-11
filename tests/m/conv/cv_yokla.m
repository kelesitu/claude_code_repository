function [y, z] = cv_yokla(k)
%CV_YOKLA  Converter test: language rules asked of MATLAB (loops over
%   empty values, switch matching, conditions, cs-lists, func2str, error
%   formatting and identifiers, parsing). One rule per k.
switch k
    case 1      % loop over a 0x3 matrix: number of passes, loop variable
        n = 0;
        for j = zeros(0, 3)
            n = n + 1;
        end
        y = [n, exist('j', 'var')];
        if exist('j', 'var')
            y = [y, size(j)];
        end
    case 2      % loop over []
        n = 0;
        for j = []
            n = n + 1;
        end
        y = [n, exist('j', 'var')];
        if exist('j', 'var')
            y = [y, size(j)];
        end
    case 3      % loop over 1:0
        n = 0;
        for j = 1:0
            n = n + 1;
        end
        y = [n, exist('j', 'var')];
        if exist('j', 'var')
            y = [y, size(j)];
        end
    case 4      % loop over a 3x0 matrix
        n = 0;
        for j = zeros(3, 0)
            n = n + 1;
        end
        y = [n, exist('j', 'var')];
        if exist('j', 'var')
            y = [y, size(j)];
        end
    case 5      % loop over an empty cell
        n = 0;
        for j = {}
            n = n + 1;
        end
        y = [n, exist('j', 'var')];
        if exist('j', 'var')
            y = [y, size(j), iscell(j)];
        end
    case 6      % loop variable changed in the body
        y = [];
        for i = 1:3
            i = i * 10; %#ok<FXSET>
            y(end + 1) = i; %#ok<AGROW>
        end
        y(end + 1) = i;
    case 7      % loop over a struct array and over a char row
        s = struct('a', {1, 20, 300});
        y = 0;
        for e = s
            y = y + e.a;
        end
        for c = 'abc'
            y = y + double(c);
        end
    case 8      % loop over a column: one pass
        n = 0;
        for v = [1; 2; 3]
            n = n + 1;
            y = v;
        end
        y = [y; n];
    case 9      % char switch value, numeric case
        y = 0;
        switch 'a'
            case 97
                y = 1;
            otherwise
                y = 2;
        end
    case 10     % numeric switch value, char case
        y = 0;
        switch 97
            case 'a'
                y = 1;
            otherwise
                y = 2;
        end
    case 11     % cell case with char and number
        y = 0;
        switch 'abc'
            case {1, 'x', 'abc'}
                y = 1;
            otherwise
                y = 2;
        end
    case 12     % numeric switch value, non-scalar numeric case
        y = 0;
        switch 2
            case [1 2]
                y = 1;
            otherwise
                y = 2;
        end
    case 13     % non-scalar switch value
        y = 0;
        switch [1 2]
            case 1
                y = 1;
        end
    case 14     % empty switch value
        y = 0;
        switch []
            case 1
                y = 1;
            otherwise
                y = 2;
        end
    case 15     % if on [], 'abc', [1 1 0]
        y = [0 0 0];
        if []
            y(1) = 1;
        end
        if 'abc'
            y(2) = 1;
        end
        if [1 1 0]
            y(3) = 1;
        end
    case 16     % if on a NaN element
        y = 0;
        if [1 NaN]
            y = 1;
        end
    case 17     % if on a cell
        y = 0;
        if {1}
            y = 1;
        end
    case 18     % && on a non-scalar operand
        y = 0;
        if [1 2] && true
            y = 1;
        end
    case 19     % || on an empty operand
        y = 0;
        if [] || true
            y = 1;
        end
    case 20     % & and | in if: [] and non-scalars
        y = [0 0 0];
        if [] & true %#ok<*BDSCA>
            y(1) = 1;
        end
        if [1 0] | [0 1]
            y(2) = 1;
        end
        if [1 0] & [1 1]
            y(3) = 1;
        end
    case 21     % && result as a value, short-circuit skips the error
        y = [true && 2, false && error('no'), true || error('no')];
    case 22     % {c{:}} and [c{:}] with an empty cell
        c = {};
        d = {c{:}}; %#ok<CCAT1>
        e = [c{:}];
        y = [size(d), size(e)];
    case 23     % same with a 1x0 cell
        c = cell(1, 0);
        d = {c{:}}; %#ok<CCAT1>
        e = [c{:}];
        y = [size(d), size(e)];
    case 24     % func2str of anonymous functions
        a = 2;
        f = @(x) a * x + 1;
        g = @(x, y) x.*y + sum([1, 2]);
        h = @() disp('a b');
        y = {func2str(f), func2str(g), func2str(h), func2str(@sin), ...
            func2str(@(v) v(end:-1:1)'), func2str(@(s) s.a{2}(1))};
    case 25     % error with one argument: no formatting
        error('x\ty %d');
    case 26     % error with id and message only: formatted
        error('a:b', 'x\ty%%');
    case 27     % error with a non-identifier first argument
        error('deger %s', 'abc');
    case 28     % one argument that looks like an identifier
        error('a:b');
    case 29     % assert without a message
        assert(false);
    case 30     % warning and lastwarn
        lastwarn('');
        warning('w:x', 'uyari %d', 3);
        [m, id] = lastwarn();
        y = {m, id};
    case 31     % dot assignment to a double
        y = 3;
        y.a = 1;
    case 32     % double into a cell by ()
        y = {1, 2};
        y(3) = 5;
    case 33     % brace index into a double
        x = 1:3;
        y = x{2};
    case 34     % missing field
        s.a = 1;
        y = s.b;
    case 35     % zero index
        x = [1 2 3];
        y = x(0);
    case 36     % fractional index
        x = [1 2 3];
        y = x(1.5);
    case 37     % anonymous function with too many inputs
        f = @(x) x;
        y = f(1, 2);
    case 38     % two outputs from an anonymous function
        f = @() deal(1, 2);
        [y, z] = f();
    case 39     % two outputs from an anonymous function of one value
        f = @(x) x + 1;
        [y, z] = f(1);
    case 40     % [] becomes a struct or a cell on assignment
        x = [];
        x(2).a = 5;
        c = [];
        c{3} = 1;
        y = [size(x), size(c)];
    case 41     % deletion in char and with logical index
        s = 'abc';
        s(2) = [];
        x = 1:5;
        x(logical([1 0 1])) = [];
        y = {s, x};
    case 42     % deal into an undefined cell, nested struct arrays
        [m{1:2}] = deal(7, 8);
        a.b.c = 1;
        a.b(2).c = 2;
        y = [m{:}, numel(a.b), a.b(2).c];
    case 43     % end in nested indexing and arithmetic
        x = 1:10;
        c = {1:3, 4:6};
        w = zeros(0, 2);
        w(end + 1, :) = [1 2];
        y = [x(end / 2), c{end}(end), x(end - 1:end), size(w)];
    case 44     % operator precedence
        x = 2;
        y = [-2^2, 2^-1, ~1 == 0, -2^-2, numel(1:3+1), 2^3^2, ...
            [1 -2], [1 - 2], [1 -2+3], [x' x'], -x', 2*-x];
    case 45     % numbers and complex literals
        y = [1e3, .5, 1i, 2j, 3e-2i, 1.5e+2, 1E-1];
    case 46     % comments, block comments and continuation
        y = [1, ... comment after continuation
            2];
        %{
        y = 0;
        %}
        y = [y, 3]; % trailing comment
    case 47     % handles to builtins and functions as arguments
        f = @(g, x) g(x);
        y = [f(@sin, 1), f(@(t) t^2, 3), ...
            cellfun(@(x) x * 2, {1, 2}), arrayfun(@(t) t^2, 1:3), ...
            cellfun('isempty', {[], 1}), cellfun(@numel, {1:4, 'ab'})];
    case 48     % cellfun with UniformOutput false and two outputs
        [y, z] = cellfun(@(x) deal(x, -x), {1, 2}, 'UniformOutput', false);
    case 49     % feval and str2func by name of a converted function
        y = [feval('cv_anon_yardim', 2), feval(str2func('cv_anon_yardim'), 3)];
    case 50     % class and isa of handles
        f = @sin;
        y = {class(f), isa(f, 'function_handle'), class(@(x) x)};
    case 51     % try without catch, catch without identifier
        y = 0;
        try
            error('a:b', 'c');
        end
        try
            error('x');
        catch
            y = 1;
        end
    case 52     % caught error fields
        try
            error('a:b', 'mesaj %d', 4);
        catch e
            y = {e.identifier, e.message, size(e.cause)};
        end
    case 53     % single-line control flow with commas
        x = 2;
        if x == 1, y = 1; elseif x == 2, y = 2; else y = 3; end
        while x < 5, x = x + 1; end
        y = [y, x];
    case 54     % undefined name
        y = qqq_tanimsiz + 1;
    case 55     % missing second output
        y = 1;
    case 56     % nargout in a call that assigns nothing
        ic_say();
        y = [ans, ic_say()]; %#ok<NOANS>
        c = {ic_say()};
        y = [y, c{1}];
    case 57     % logical growth and growth of a scalar
        x = 5;
        x(2, 3) = 1;
        b = true;
        b(3) = true;
        y = {x, b, class(b)};
    case 58     % char growth pads with char(0)
        s = 'ab';
        s(4) = 'c';
        y = double(s);
    case 59     % while on an empty condition, nested break
        n = 0;
        while []
            n = n + 1;
        end
        for i = 1:3
            for j = 1:3
                if j == 2
                    break;
                end
                n = n + 10;
            end
        end
        y = n;
    case 60     % increments inside a switch inside a loop, continue
        y = 0;
        for i = 1:6
            switch mod(i, 3)
                case 0
                    continue;
                case 1
                    y = y + i;
                otherwise
                    y = y + 100;
            end
        end
    case 61     % [s.f] = deal over a struct array, [s(i).f], ~ in the list
        s = struct('a', {1, 2, 3});
        [s.a] = deal(0);
        [s(2:3).b] = deal('x', 'yz');
        c = {1, 2, 3};
        [a, c{2:3}, ~] = deal(10, 20, 30, 40);
        y = {[s.a], s(3).b, size(s(1).b), a, c};
    case 62     % cs targets filled by a handle call and by c{:}
        f = @() deal(5, 6);
        [m{1:2}] = f();
        d = {7, 8, 9};
        [p, q{1:2}] = d{:};
        y = {m, p, q};
    case 63     % [c{:}] = with an existing 2x2 cell, c{1, :}
        c = cell(2, 2);
        [c{:}] = deal(1, 2, 3, 4);
        [c{1, :}] = deal('a', 'b');
        y = c;
end
end

function n = ic_say()
n = nargout;
end

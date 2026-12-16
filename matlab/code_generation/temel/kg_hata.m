function o = kg_hata(x, k) %#codegen
%KG_HATA  Error identifiers and messages of validateattributes and of the
%   text, number-conversion and missing-data functions. Each value of k
%   makes one check fail, so every case ends in an error (the reference
%   holds its identifier and message). Only the MATLAB results are
%   recorded: MATLAB Coder may reject checks that fail on constants.
%   x : double row vector (variable length)
%   k : case number, a double scalar

o.k = k;
switch k
    case 1
        validateattributes(-abs(x) - 1, {'numeric'}, {'positive'});
    case 2
        validateattributes(-abs(x) - 1, {'numeric'}, {'positive'}, 'myfun', 'x', 2);
    case 3
        validateattributes(x, {'single', 'int8'}, {});
    case 4
        validateattributes(x, {'numeric'}, {'size', [2 NaN]});
    case 5
        validateattributes(x, {'numeric'}, {'>', 1e6}, 'myfun', 'x');
    case 6
        validateattributes(x, {'numeric'}, {'scalar'}, 3);
    case 7
        validateattributes([3 2 1], {'numeric'}, {'increasing'});
    case 8
        validateattributes(x + 0.5, {'numeric'}, {'integer'});
    case 9
        validateattributes([x NaN], {'numeric'}, {'nonnan'});
    case 10
        validateattributes([x Inf], {'numeric'}, {'finite'});
    case 11
        validateattributes(x', {'numeric'}, {'row'});
    case 12
        validateattributes(x, {'numeric'}, {'column'});
    case 13
        validateattributes(x, {'numeric'}, {'numel', 99});
    case 14
        validateattributes(x, {'numeric'}, {'ncols', 99});
    case 15
        validateattributes(x, {'numeric'}, {'nrows', 99});
    case 16
        validateattributes(zeros(0, 3), {'numeric'}, {'nonempty'});
    case 17
        validateattributes(-abs(x) - 1, {'numeric'}, {'nonnegative'});
    case 18
        validateattributes(0 * x, {'numeric'}, {'nonzero'});
    case 19
        validateattributes([1 2; 3 4], {'numeric'}, {'diag'});
    case 20
        validateattributes(ones(2, 3), {'numeric'}, {'square'});
    case 21
        validateattributes(x + 1i, {'numeric'}, {'real'});
    case 22
        validateattributes([0 2], {'numeric'}, {'binary'});
    case 23
        validateattributes(3, {'numeric'}, {'even'});
    case 24
        validateattributes(x, {'numeric'}, {'<=', -1e6});
    case 25
        validateattributes(ones(2, 2, 2), {'numeric'}, {'2d'});
    case 26
        validateattributes(x, {'numeric'}, {'ndims', 3});
    case 27
        validateattributes(x, {'char'}, {}, 'myfun');
    case 29
        validateattributes([1 2 3], {'numeric'}, {'decreasing'});
    case 30
        validateattributes([1 3 2], {'numeric'}, {'nondecreasing'});
    case 31
        validateattributes([1 3 2], {'numeric'}, {'nonincreasing'});
    case 32
        validateattributes(2, {'numeric'}, {'odd'});
    case 33
        validateattributes(ones(2, 3), {'numeric'}, {'size', [NaN NaN 2]});
    case 34
        validateattributes(x, {'numeric'}, {'>=', 10}, 'myfun');
    case 35
        validateattributes(x, {'numeric'}, {'scalar'}, 'myfun', 'x');
    case 36
        validateattributes(x, {'numeric'}, {'scalar'}, '', 'x');
    case 37
        validateattributes(ones(2), {'numeric'}, {'vector'});
    case 38
        validateattributes(ones(2, 2, 2, 2), {'numeric'}, {'3d'});
    case 39
        validateattributes(x, {'logical'}, {});
    case 40
        validateattributes('a', {'numeric'}, {});
    case 41
        validateattributes(int8(1), {'float'}, {});
    case 42
        validateattributes(x, {'numeric'}, {'size', [1 2]});
    case 43
        validateattributes(x, {'numeric'}, {'>', 0.5});
    case 44
        validateattributes(x, {'numeric'}, {'<=', pi / 2});
    case 45
        validateattributes(x, {'numeric'}, {'nosuchattribute'});
    case 46
        dec2bin(-1);
    case 47
        dec2bin(1.5);
    case 48
        dec2hex(-1);
    case 49
        bin2dec('102');
    case 50
        hex2dec('1G');
    case 51
        hex2num('12345678901234567');
    case 52
        dec2base(-1, 3);
    case 53
        strip('abc', 'middle');
    case 54
        extractAfter('abc', 5);
    case 55
        extractBefore('abc', 0);
    case 56
        insertAfter('abc', 4, 'x');
    case 57
        eraseBetween('abc', 3, 1);
    case 58
        count(5, 'a');
    case 59
        replace('abc', {'a', 'b'}, {'1', '2', '3'});
    case 60
        fillmissing(x, 'nosuchmethod');
    case 61
        rmmissing(x, 3);
    case 62
        discretize(x, [3 2 1]);
    case 64
        validateattributes(x, {}, {'vector'});   % R2019b: {} accepts no class
    otherwise
        validateattributes(x, {'numeric'}, {'<', -1e6});
end
end


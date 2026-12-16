function o = kg_hata(x, k) %#codegen
%KG_HATA  Error identifiers and messages of validateattributes. Each
%   value of k makes one check fail, so every case ends in an error (the
%   reference holds its identifier and message). Only the MATLAB results
%   are recorded: MATLAB Coder may reject checks that fail on constants.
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
    otherwise
        validateattributes(x, {'numeric'}, {'<', -1e6});
end
end


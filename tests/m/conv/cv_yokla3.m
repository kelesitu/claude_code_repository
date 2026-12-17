function [y, w] = cv_yokla3(k)
%CV_YOKLA3  Converter test: rules asked of MATLAB about ranges. Cases 1-12:
%   a colon range with non-integer operands written inside an index
%   (x(1.5:3) and similar, read and assigned), whose result and warning
%   are not documented. Cases 13-16: the values of a for-loop variable over
%   fractional ranges (count, every value, the last one). y is the value
%   (or the error message), w the last warning {message, identifier}.
lastwarn('', '');
x = 10:10:100;
A = reshape(1:16, 4, 4);
try
    switch k
        case 1
            y = x(1.5:3);
        case 2
            y = x(0.5:2);
        case 3
            y = x(1.2:2.7);
        case 4
            y = x(2.5:-1:1);
        case 5
            y = x(2.5:3.5);
        case 6
            y = x(1.4:1:3.6);
        case 7
            y = A(:, 1.5:2);
        case 8
            y = A(1.5:3, 2);
        case 9
            x(1.5:3) = 0;
            y = x;
        case 10
            r = 1.5:3;
            y = x(r);
        case 11
            y = x(1:0.5:3);
        case 12
            y = x(end - 1.5:end);
        case 13
            y = loopvals(0, 0.1, 1);
        case 14
            y = [loopvals(0, 1/3, 1), NaN, loopvals(-0.5, 0.25, 0.5), NaN, loopvals(10, -3, -5)];
        case 15
            y = [loopvals(0, 0.7, 7), NaN, loopvals(0, -0.1, -1), NaN, loopvals(1, 0.2, 2.0000000000000004)];
        case 16
            y = [loopvals(0, 0.1, 0.30000000000000004), NaN, loopvals(0, 0.1, 0.3), NaN, ...
                loopvals(1e15, 1, 1e15 + 5) - 1e15, NaN, loopvals(0.1, 0.1, 0.5)];
    end
catch e
    y = e.message;
end
[m, id] = lastwarn();
w = {m, id};
end

function v = loopvals(a, d, b)
% count, values and last value of the loop variable
v = [];
for t = a:d:b
    v(end + 1) = t; %#ok<AGROW>
end
v = [numel(v), v];
end

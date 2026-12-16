function t = strjust(s, justify)
%STRJUST  Justify the rows of a character array (mrt library): 'right'
%   (default), 'left' or 'center'; only blanks move.
if nargin < 2
    justify = 'right';
end
t = s;
[m, n] = size(s);
for i = 1:m
    r = s(i, :);
    nz = find(r ~= ' ' & r ~= char(0));
    if isempty(nz)
        continue;
    end
    body = r(nz(1):nz(end));
    nb = numel(body);
    switch lower(justify)
        case 'right'
            lead = n - nb;
        case 'left'
            lead = 0;
        case 'center'
            lead = floor((n - nb) / 2);
        otherwise
            error('MATLAB:strjust:UnknownJustification', 'Unknown justification.');
    end
    row = repmat(' ', 1, n);
    row(lead + 1:lead + nb) = body;
    t(i, :) = row;
end
end

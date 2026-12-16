function [a, b] = ipcl_arasi(s, bas, son, args, ad)
%IPCL_ARASI  (mrt library helper) Ranges a(k):b(k) of s between start and
%   end markers (positions or texts) for eraseBetween/replaceBetween;
%   args: {'Boundaries', 'inclusive' | 'exclusive'}.
sayi = isnumeric(bas);
if sayi ~= isnumeric(son)
    error(['MATLAB:' ad ':MixedStartEnd'], 'Start and end must both be positions or both be text.');
end
dahil = sayi;
if ~isempty(args)
    if numel(args) ~= 2 || ~strcmpi(args{1}, 'Boundaries')
        error(['MATLAB:' ad ':ParameterMismatch'], 'Unknown parameter name.');
    end
    if strcmpi(args{2}, 'inclusive')
        dahil = true;
    elseif strcmpi(args{2}, 'exclusive')
        dahil = false;
    else
        error(['MATLAB:' ad ':InvalidBoundaries'], 'Boundaries must be ''inclusive'' or ''exclusive''.');
    end
end
n = numel(s);
if sayi
    ipcl_konum(bas, 1, n + 1);
    ipcl_konum(son, 0, n);
    if son < bas - 1
        error('MATLAB:string:InvalidPositionLocation', ...
            'Numeric start position must come before numeric end position.');
    end
    if dahil
        a = bas;
        b = son;
    else
        a = bas + 1;
        b = son - 1;
    end
    return;
end
a = zeros(1, 0);
b = zeros(1, 0);
i = 1;
while i <= n
    [p, L] = ipcl_desen_bul(s(i:end), bas, false);
    if isempty(p)
        break;
    end
    sb = i + p(1) - 1;
    se = sb + L(1) - 1;
    [q, M] = ipcl_desen_bul(s(se + 1:end), son, false);
    if isempty(q)
        break;
    end
    eb = se + q(1);
    ee = eb + M(1) - 1;
    if dahil
        a(end + 1) = sb; %#ok<AGROW>
        b(end + 1) = ee; %#ok<AGROW>
    else
        a(end + 1) = se + 1; %#ok<AGROW>
        b(end + 1) = eb - 1; %#ok<AGROW>
    end
    i = ee + 1;
end
end

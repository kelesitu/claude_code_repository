function s = strip(str, side, padch)
%STRIP  Remove leading and/or trailing whitespace or a pad character (mrt
%   library): strip(str[, side][, padChar]), side 'both' (default),
%   'left' or 'right'.
ipcl_metin_kontrol(str, 'strip');
if nargin < 2
    side = 'both';
    padch = '';
elseif nargin < 3
    if ischar(side) && any(strcmpi(side, {'both', 'left', 'right'}))
        padch = '';
    elseif ischar(side) && numel(side) == 1
        padch = side;
        side = 'both';
    else
        yanHata();
    end
end
if ~(ischar(side) && any(strcmpi(side, {'both', 'left', 'right'})))
    yanHata();
end
if ~isempty(padch) && ~(ischar(padch) && numel(padch) == 1)
    error('MATLAB:strip:InvalidPadCharacter', 'Pad character must be a single character.');
end
if ischar(str)
    s = kirp(str, lower(side), padch);
else
    s = str;
    for k = 1:numel(str)
        s{k} = kirp(str{k}, lower(side), padch);
    end
end
end

function t = kirp(s, side, padch)
if isempty(padch)
    bos = isspace(s);
else
    bos = (s == padch);
end
n = numel(s);
i = 1;
j = n;
if ~strcmp(side, 'right')
    while i <= n && bos(i)
        i = i + 1;
    end
end
if ~strcmp(side, 'left')
    while j >= i && bos(j)
        j = j - 1;
    end
end
t = s(i:j);
if isempty(t)
    t = reshape(t, 1, 0);
end
end

function yanHata()
error('MATLAB:string:OptionMustBeOneOf', ...
    'Option must be ''left'', ''right'', or ''both'', or it must be exactly one character.');
end

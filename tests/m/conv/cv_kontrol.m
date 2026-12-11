function [r, msg, hata] = cv_kontrol(mode, x)
%CV_KONTROL  Converter test: switch, try/catch, error, loops.
r = 0;
msg = '';
hata = 0;
switch mode
    case 'topla'
        r = sum(x);
    case {'carp', 'mul'}
        r = prod(x);
    case 3
        r = -1;
    otherwise
        r = NaN;
end
try
    if x(1) < 0
        error('cv:negatif', 'negatif deger: %g', x(1));
    end
    r = r + x(1);
catch err
    msg = [err.identifier '|' err.message];
end
try
    y = x(10);
    r = r + y;
catch
    hata = 1;
end
k = 0;
for i = 1:10
    if mod(i, 2) == 0
        continue;
    end
    if i > 7
        break;
    end
    k = k + i;
end
r = r + k;
n = 0;
while true
    n = n + 1;
    if n >= 4
        break;
    end
end
r = r + n;
for i = []
    r = r + 1000;
end
j = 5;
for j = zeros(0, 3)
    r = r + 1;
end
end

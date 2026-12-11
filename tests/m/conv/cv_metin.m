function [s, n] = cv_metin(ad, k)
%CV_METIN  Converter test: character arrays and text functions.
s = sprintf('%s-%d', ad, k);
s = [s, '_', upper(ad)];
parca = strsplit('a,b,,c', ',');
n = numel(parca);
s = strrep(s, '-', '+');
if strcmp(ad, 'abc')
    s = [s 'E'];
end
t = ['x', sprintf('%d', k)];
s = [s, t];
n(end + 1) = double(s(1));
c = {'bir', 'iki'};
n(end + 1) = sum(strcmp(c, 'iki'));
n(end + 1) = numel(regexprep('aaa', 'a', 'bb'));
n(end + 1) = str2double('2.5') * 2;
switch lower(ad)
    case 'abc'
        n(end + 1) = 1;
    otherwise
        n(end + 1) = 2;
end
m = ['ab'; 'cd'];
n(end + 1) = size(m, 1);
s = [s, m(2, :), char([72 105])];
u = 'Merhaba Dunya';
n(end + 1) = numel(strfind(u, 'a'));
n(end + 1) = isempty(strtrim('   '));
end

function G = kg_girdiler()
%KG_GIRDILER  Input sets for the Language Fundamentals code-generation
%   tests. Each field holds a cell of cases; each case is the argument list
%   of the matching kg_<name> function.

G.matris = {
    {[1 -2 3.5 0; 4 5 -6 2; 0.5 7 8 -1], [3 -1 2.5 0 -4 7], 4}
    {[2 1; -3 4], [0 5], 1}
    {[1 2; 1 0; 3 2; 1 2], [2 2 1 2], 3}
    {reshape(1:15, 3, 5) - 7, [-2 -1 NaN 4], 2}
    };

G.veri = {
    {[-2.5 0.4 1.5 300 -70000 NaN Inf -Inf 3e9 1e20 -0.5], ...
     int32([-7 0 5 2147483647 -2147483648 100]), ...
     uint8([0 1 15 100 200 255]), '  Elma ve armut 42 '}
    {[0.5 -0.5], int32([1 -1]), uint8([7 8]), 'abc'}
    {[127.5 -128.5 65535.5 4294967295.5 2^63 -2^63], int32([3 -3 1000000]), uint8(128), 'a b	c'}
    };

G.islec = {
    {[1 -2 3; 4 0 -6; 0.5 7 2], [2 0 -1; 4 0 3; -0.5 1 2], [3 1 2 3 5 1], [2 3 4 3 7]}
    {[1 2 3 4; -1 -2 -3 -4], [4 3 2 1; 0 1 0 1], [1 1 1], 1}
    {[0.1 0.2; 0.3 0.4], [-1 1; 2 -2], [5 NaN 2 NaN], [NaN 2 9]}
    };

G.dongu = {
    {6, [3 -1 0 2.5 NaN 4], 'Elma'}
    {0, [1 2], 'ARMUT'}
    {27, [5 7 0], 'zzz'}
    {1, [-3 -2], 'ayva'}
    };

G.metin = {
    {'  Elma ve armut 42 ', [0 1 5 255 1023]}
    {'abc', 7}
    {['a b' char(9) 'c'], [16 4095 65535 2^40]}
    {'banana bandana', [3 8 100]}
    };

G.eksik = {
    {[NaN 1 NaN NaN 4 NaN 0 7], [1 NaN 3; NaN 5 6; 7 8 NaN; 2 2 2]}
    {[2 NaN 5 0 NaN 9.5], [4 3; 2 1; 2 5]}
    {[-3 -0.5 0.5 1 2.5 9 NaN], [NaN NaN; 1 2; NaN 4]}
    };

G.program = {
    {[3 -1 2.5], 'Elma'}
    {[1 2], 'x'}
    {[-4 0 7 8 1], 'armut ve elma'}
    };

G.hata = cell(28, 1);                    % one failing check per case
for k = 1:28
    G.hata{k} = {[1 -2 3], k};
end
end

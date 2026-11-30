function cases = ip_ref_cases_construct()
%IP_REF_CASES_CONSTRUCT  Constructors: ss, tf, zpk, genss, tunableGain,
%   AnalysisPoint, ultidyn, sumblk.
rng(101, 'twister');
L = {};
L = ip_ref_section(L, 'construct/ss', @sec_ss);
L = ip_ref_section(L, 'construct/tf', @sec_tf);
L = ip_ref_section(L, 'construct/zpk', @sec_zpk);
L = ip_ref_section(L, 'construct/genss', @sec_genss);
L = ip_ref_section(L, 'construct/control_design_blocks', @sec_control_design_blocks);
L = ip_ref_section(L, 'construct/sumblk', @sec_sumblk);
cases = [L{:}];
end

function L = sec_ss()
L = {};
% ---- ss ----------------------------------------------------------------
dims = [0 1 1; 1 1 1; 3 1 1; 4 2 3; 5 3 2; 2 2 2];
Tss = [0 0.1 -1];
for d = 1:size(dims, 1)
    for t = 1:numel(Tss)
        Ts = Tss(t);
        [A, B, C, D] = ip_ref_rabcd(dims(d, 1), dims(d, 2), dims(d, 3), Ts);
        id = sprintf('construct/ss/nx%d_ny%d_nu%d/Ts%g', dims(d, :), Ts);
        if Ts == 0
            L{end+1} = ip_ref_eval(id, 'ss', {A, B, C, D}); %#ok<*AGROW>
        else
            L{end+1} = ip_ref_eval(id, 'ss', {A, B, C, D, Ts});
        end
    end
end
[A, B, C] = ip_ref_rabcd(3, 2, 2, 0);
L{end+1} = ip_ref_eval('construct/ss/Dscalar0', 'ss', {A, B, C, 0});
L{end+1} = ip_ref_eval('construct/ss/static', 'ss', {[1 2 3; 4 5 6]});
L{end+1} = ip_ref_eval('construct/ss/static_Ts', 'ss', {[1 2; 3 4], 0.1});
L{end+1} = ip_ref_eval('construct/ss/scalar', 'ss', {2.5});
L{end+1} = ip_ref_eval('construct/ss/empty', 'ss', {[], [], [], []});
L{end+1} = ip_ref_eval('construct/ss/err_dims', 'ss', {eye(2), ones(3, 1), ones(1, 2), 0});
end

function L = sec_tf()
L = {};
% ---- tf ----------------------------------------------------------------
siso = { ...
    'strict',      [1],         [1 2 3]; ...
    'nonmonic',    [2 4],       [2 4 6]; ...
    'numlead0',    [0 0 1],     [1 2 3]; ...
    'biproper',    [1 2 3],     [1 5 6]; ...
    'denlead0',    [1 0],       [0 1 3 2]; ...
    'static',      3,           1; ...
    'improper',    [1 2 3 4],   [1 2]; ...
    'zeronum',     0,           [1 1]; ...
    'intcoef',     [1 1],       [1 3 2]};
for t = [0 0.1]
    for i = 1:size(siso, 1)
        id = sprintf('construct/tf/siso_%s/Ts%g', siso{i, 1}, t);
        if t == 0
            L{end+1} = ip_ref_eval(id, 'tf', {siso{i, 2}, siso{i, 3}});
        else
            L{end+1} = ip_ref_eval(id, 'tf', {siso{i, 2}, siso{i, 3}, t});
        end
    end
end
numM = {1, [1 2]; [3 4], 2};
denM = {[1 2], [1 3 2]; [1 1], [1 5]};
L{end+1} = ip_ref_eval('construct/tf/mimo2x2', 'tf', {numM, denM});
L{end+1} = ip_ref_eval('construct/tf/mimo2x2/Ts0.2', 'tf', {numM, denM, 0.2});
L{end+1} = ip_ref_eval('construct/tf/commonden', 'tf', {{1, [1 2]}, [1 3 2]});
L{end+1} = ip_ref_eval('construct/tf/static_matrix', 'tf', {[1 2; 3 4]});
L{end+1} = ip_ref_eval('construct/tf/s', 'tf', {'s'});
L{end+1} = ip_ref_eval('construct/tf/z_Ts0.1', 'tf', {'z', 0.1});
L{end+1} = ip_ref_eval('construct/tf/z_noTs', 'tf', {'z'});
[~, nr, dr] = ip_ref_rtf(2, 3, 3, 0, struct('monic', false));
L{end+1} = ip_ref_eval('construct/tf/random2x3', 'tf', {nr, dr});
end

function L = sec_zpk()
L = {};
% ---- zpk ---------------------------------------------------------------
L{end+1} = ip_ref_eval('construct/zpk/nozero', 'zpk', {[], [-1 -2], 3});
L{end+1} = ip_ref_eval('construct/zpk/complex', 'zpk', ...
    {[-1+2i, -1-2i], [-3, -0.5+1i, -0.5-1i], 2});
L{end+1} = ip_ref_eval('construct/zpk/unordered', 'zpk', ...
    {[2; -1], [-0.5-1i; -3; -0.5+1i; 0], -1.5});
L{end+1} = ip_ref_eval('construct/zpk/rowvectors', 'zpk', {[1 2], [-1 -2 -3], 1});
L{end+1} = ip_ref_eval('construct/zpk/static', 'zpk', {4});
L{end+1} = ip_ref_eval('construct/zpk/s', 'zpk', {'s'});
L{end+1} = ip_ref_eval('construct/zpk/z_Ts0.1', 'zpk', {'z', 0.1});
L{end+1} = ip_ref_eval('construct/zpk/Ts0.1', 'zpk', {[0.5], [0.2 -0.3], 1, 0.1});
[~, z, p, k] = ip_ref_rzpk(2, 2, 3, 1, 0);
L{end+1} = ip_ref_eval('construct/zpk/mimo2x2', 'zpk', {z, p, k});
L{end+1} = ip_ref_eval('construct/zpk/zerogain', 'zpk', {[-1], [-2 -3], 0});
end

function L = sec_genss()
L = {};
% ---- genss -------------------------------------------------------------
[A, B, C, D] = ip_ref_rabcd(3, 2, 2, 0);
L{end+1} = ip_ref_eval('construct/genss/numeric', 'genss', {A, B, C, D});
L{end+1} = ip_ref_eval('construct/genss/numeric_Ts', 'genss', {A, B, C, D, 0.1});
L{end+1} = ip_ref_eval('construct/genss/from_ss', 'genss', {ss(A, B, C, D)});
L{end+1} = ip_ref_eval('construct/genss/from_tf', 'genss', {tf(1, [1 2 3])});
end

function L = sec_control_design_blocks()
L = {};
% ---- control design blocks ---------------------------------------------
L{end+1} = ip_ref_eval('construct/tunableGain/1x1', 'tunableGain', {'K', 1, 1});
L{end+1} = ip_ref_eval('construct/tunableGain/2x3', 'tunableGain', {'K', 2, 3});
L{end+1} = ip_ref_eval('construct/tunableGain/init', 'tunableGain', {'K', [1 2; 3 4]});
L{end+1} = ip_ref_eval('construct/tunableGain/setvalue', 'setgainK', ...
    {tunableGain('K', 2, 2), [0.5 -1; 2 3]});
L{end+1} = ip_ref_eval('construct/AnalysisPoint/1', 'AnalysisPoint', {'X'});
L{end+1} = ip_ref_eval('construct/AnalysisPoint/3', 'AnalysisPoint', {'X', 3});
L{end+1} = ip_ref_eval('construct/ultidyn/1x1', 'ultidyn', {'delta', [1 1]});
L{end+1} = ip_ref_eval('construct/ultidyn/2x2', 'ultidyn', {'delta', [2 2]});
end

function L = sec_sumblk()
L = {};
% ---- sumblk ------------------------------------------------------------
L{end+1} = ip_ref_eval('construct/sumblk/e_r_minus_y', 'sumblk', {'e = r - y'});
L{end+1} = ip_ref_eval('construct/sumblk/vector2', 'sumblk', {'e = r - y', 2});
L{end+1} = ip_ref_eval('construct/sumblk/three', 'sumblk', {'u = u1 + u2 - u3'});
L{end+1} = ip_ref_eval('construct/sumblk/plus', 'sumblk', {'e = r + y'});
L{end+1} = ip_ref_eval('construct/sumblk/vector3', 'sumblk', {'v = a - b + c', 3});
end

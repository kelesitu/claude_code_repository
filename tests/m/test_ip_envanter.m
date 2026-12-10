function test_ip_envanter()
%TEST_IP_ENVANTER  ip_envanter on a small made-up code base (Octave or
%   MATLAB, from the repository root):
%     octave-cli -q --eval "addpath('tests/m'); test_ip_envanter"
%   MATLAB's which is replaced by a fixed resolver (the 'Cozucu' option)
%   so the result does not depend on the installed toolboxes. Checks the
%   call/construct counts, the followed user function, and that no user
%   identifier, text or value reaches the report or the .mat file.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root, 'matlab', 'faz1'));
d = tempname;
mkdir(d);
c = onCleanup(@() rmdirq(d));
yaz(fullfile(d, 'gizliamac.m'), {
    'function [f, g] = gizliamac(x, ~)'
    '% gizli yorum'
    'gizliKaz = tunableGain(''Kgizli'', 1, 1);'
    'gizliKaz.Gain.Value = x(1);'
    'gizliTes = tf(1, [1 2 1]);'
    'gizliTes.InputName = ''ugizli''; gizliTes.OutputName = ''ygizli'';'
    'gizliTop = sumblk(''egizli = rgizli - ygizli'');'
    'gizliKap = connect(gizliTes, gizliKaz, gizliTop, ''rgizli'', ''ygizli'');'
    'gizliFrk = logspace(-2, 2, 200);'
    'gizliYan = freqresp(gizliKap, gizliFrk);'
    'gizliGen = zeros(numel(gizliFrk), 1);'
    'for gizliSay = 1:numel(gizliFrk)'
    '    gizliGen(gizliSay) = max(abs(squeeze(gizliYan(:, :, gizliSay))));'
    'end'
    '[gizliTepe, gizliYer] = max(gizliGen, [], 1);'
    'gizliKay.gizlialan = gizliTepe; gizliKay.(gizliAlan(1)) = gizliYer;'
    'gizliHcr = {1, ''gizlimetin''}; gizliBir = [gizliHcr{:}];'
    'gizliKare = @(t) t.^2 + x(1);'
    'f = gizliKare(gizliTepe) + sum(cellfun(@isempty, gizliHcr)) + norm(x, 2) - 1i*pi + 123.456;'
    'if nargout > 1'
    '    g = gizliyardimci(x)'';'
    'end'
    'gizliGen(2) = [];'
    'gizliSon = sort(gizliGen, ''descend'');'
    'function t = gizliAlan(k)'
    't = sprintf(''gizli%d'', k);'
    });
yaz(fullfile(d, 'gizliyardimci.m'), {
    'function y = gizliyardimci(x)'
    'y = 2 * x;'
    'while any(y > 1e3)'
    '    y = y / 2;'
    'end'
    });
% resolver: MATLAB/toolbox names by a fixed table, the two user files
tab = struct('tunableGain', 'Control', 'tf', 'Control', 'sumblk', 'Control', ...
    'connect', 'Control', 'freqresp', 'Control', 'logspace', 'MATLAB', 'zeros', 'MATLAB', ...
    'numel', 'MATLAB', 'max', 'MATLAB', 'abs', 'MATLAB', 'squeeze', 'MATLAB', ...
    'sum', 'MATLAB', 'cellfun', 'MATLAB', 'isempty', 'MATLAB', 'norm', 'MATLAB', ...
    'pi', 'MATLAB', 'nargout', 'MATLAB', 'sprintf', 'MATLAB', 'any', 'MATLAB', ...
    'sort', 'MATLAB');
coz = @(name, file) fakecoz(name, file, d, tab);
rap = fullfile(d, 'out', 'envanter.txt');
R = ip_envanter({fullfile(d, 'gizliamac.m')}, 'Cozucu', coz, 'Rapor', rap, ...
    'Calistir', {@() gizliyardimci_cagir(d)});
nf = 0;
% two files scanned (the helper followed)
nf = nf + chk(numel(R.dosyalar) == 2, 'iki dosya taranmali');
nf = nf + chk(all(cellfun(@isempty, {R.dosyalar.hata})), 'ayristirma hatasi olmamali');
F = R.fonksiyonlar;
n = @(a) F(strcmp({F.ad}, a)).n;
nf = nf + chk(n('max') == 2 && n('numel') == 2 && n('tunableGain') == 1, 'cagri sayilari');
mx = F(strcmp({F.ad}, 'max'));
nf = nf + chk(any(strcmp(mx.bicim, '[2 cikis] = ad(ifade, [], 1) x1')), 'max bicimi');
st = F(strcmp({F.ad}, 'sort'));
nf = nf + chk(any(strcmp(st.bicim, 'y = ad(ifade, ''descend'') x1')), 'sort bicimi');
cf = F(strcmp({F.ad}, 'connect'));
nf = nf + chk(any(strcmp(cf.bicim, 'y = ad(ifade, ifade, ifade, ''<metin>'', ''<metin>'') x1')), ...
    'connect bicimi');
ie = F(strcmp({F.ad}, 'isempty'));
nf = nf + chk(any(strcmp(ie.bicim, '@ad (tutamac) x1')), 'tutamac');
nf = nf + chk(cf.ctrl && cf.liste, 'connect ctrl ve listede');
Y = R.yapilar;
y = @(a) sum([Y(strcmp({Y.ad}, a)).n]);
nf = nf + chk(y('for (aralik)') == 1 && y('while') == 1 && y('silme (x(i) = [])') == 1, 'yapilar');
nf = nf + chk(y('cagri: kullanici fonksiyonu') == 1 && y('cagri: yerel/ic ice fonksiyon') == 1, ...
    'kullanici/yerel cagrilar');
nf = nf + chk(y('dinamik alan atama s.(f) =') == 1 && y('virgul listesi birlestirme [c{:}]') == 1, ...
    'dinamik alan, virgul listesi');
A = R.alanlar;
nf = nf + chk(any(strcmp({A.ad}, '.Value (yazma)')) && any(strcmp({A.ad}, '<alan> (yazma)')), ...
    'alan adlari');
nf = nf + chk(R.kullanici_fonk == 1, 'kullanici fonksiyon sayisi');
nf = nf + chk(numel(R.profil.sure) == 1 && isfinite(R.profil.sure(1)), 'calistirma suresi');
% privacy: no user identifier, text or value in the outputs
gizli = {'gizli', '123.456', '1e3'};
txt = fileread(rap);
m = fullfile(d, 'out', 'envanter.mat');
S = load(m);
mtxt = evalc('disp(struct2cell(S.R))');
mtxt = [mtxt, serialize(S.R)];
for i = 1:numel(gizli)
    nf = nf + chk(isempty(strfind(lower(txt), lower(gizli{i}))), ['raporda: ', gizli{i}]); %#ok<STREMP>
    nf = nf + chk(isempty(strfind(lower(mtxt), lower(gizli{i}))), ['.mat icinde: ', gizli{i}]); %#ok<STREMP>
end
yk = fileread(fullfile(d, 'ip_envanter_dosyalar.txt'));
nf = nf + chk(~isempty(strfind(yk, 'gizliamac.m')), 'yerel eslesme dosyasi'); %#ok<STREMP>
if nf > 0
    fprintf('%s\n', txt);
    error('test_ip_envanter: %d FAIL', nf);
end
fprintf('test_ip_envanter: tamam\n');
end

function gizliyardimci_cagir(d)
addpath(d);
c = onCleanup(@() rmpath(d));
gizliyardimci([1 2]);
end

function [grp, kat, yol, ek] = fakecoz(name, file, d, tab) %#ok<INUSL>
yol = '';
ek = {};
if isfield(tab, name)
    grp = tab.(name);
    kat = [grp, '/test'];
    if strcmp(name, 'norm')
        ek = {'Control'};
    end
elseif exist(fullfile(d, [name, '.m']), 'file')
    grp = 'kullanici';
    kat = '';
    yol = fullfile(d, [name, '.m']);
else
    grp = 'bulunamadi';
    kat = '';
end
end

function n = chk(ok, msg)
n = 0;
if ~ok
    fprintf('FAIL: %s\n', msg);
    n = 1;
end
end

function s = serialize(x)
% every char and cellstr content of a struct, recursively
s = '';
if ischar(x)
    s = x(:)';
elseif iscell(x)
    for i = 1:numel(x)
        s = [s, ' ', serialize(x{i})]; %#ok<AGROW>
    end
elseif isstruct(x)
    f = fieldnames(x);
    for k = 1:numel(x)
        for i = 1:numel(f)
            s = [s, ' ', f{i}, ' ', serialize(x(k).(f{i}))]; %#ok<AGROW>
        end
    end
end
end

function yaz(p, L)
fid = fopen(p, 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function rmdirq(d)
try
    rmdir(d, 's');
catch
end
end

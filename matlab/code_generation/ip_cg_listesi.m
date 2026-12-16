function L = ip_cg_listesi(varargin)
%IP_CG_LISTESI  List the functions of MATLAB documentation categories and
%   whether their reference page has the "C/C++ Code Generation" extended
%   capability, from the documentation installed with MATLAB (docroot).
%
%   L = ip_cg_listesi()
%   L = ip_cg_listesi('Kategori', {'language-fundamentals', 'mathematics'})
%   L = ip_cg_listesi('Tum', false)     % skip the scan of all ref pages
%
%   The category tree is taken from docroot/matlab/helptoc.xml when it is
%   there; otherwise (and in addition) the category pages are read
%   breadth first: a page belongs to the first category that reaches it,
%   and the other top-level MATLAB categories are never entered. Every
%   function reference page (matlab/ref/<name>.html) linked from a
%   category page is read. For each function the list gives the category
%   path, the name and:
%     cg = 1  the page lists C/C++ Code Generation
%     cg = 0  it does not
%   With 'Tum' (default true) all other ref pages are read as well and the
%   ones with C/C++ Code Generation that no category reached are listed at
%   the end, so nothing is missed.
%
%   The list goes to matlab/code_generation/out/cg_listesi.txt (send this
%   file back) and cg_listesi.mat. It holds only MATLAB's own function and
%   category names and page counts.
%
%   Needs the documentation installed locally (Preferences > Help >
%   Documentation location: "Installed locally").

o = struct('Kategori', {{'language-fundamentals', 'mathematics'}}, 'Tum', true, ...
    'Kok', '');
for i = 1:2:numel(varargin)
    o.(varargin{i}) = varargin{i + 1};
end
if ischar(o.Kategori), o.Kategori = {o.Kategori}; end

kok = o.Kok;
if isempty(kok)
    kok = fullfile(docroot, 'matlab');
end
if ~exist(fullfile(kok, [o.Kategori{1} '.html']), 'file')
    error('ip_cg_listesi:doc', ['Category page not found under %s. Install the ' ...
        'documentation locally (Preferences > Help) and try again.'], kok);
end
tani = {};                           % diagnostic lines

% ---- category tree from helptoc.xml -------------------------------------
toc = toc_agaci(fullfile(kok, 'helptoc.xml'));
tani{end + 1} = sprintf('helptoc.xml: %d category entries', numel(fieldnames_safe(toc)));

% ---- top-level categories (never entered unless asked for) --------------
ust = ust_kategoriler(kok, toc);
ust = setdiff(ust, o.Kategori);
tani{end + 1} = sprintf('other top-level categories excluded (%d): %s', numel(ust), strjoin(ust, ' '));

% ---- breadth-first walk -------------------------------------------------
L = struct('kategori', {}, 'ad', {}, 'cg', {}, 'sayfa', {}, 'kaynak', {});
fonk = containers.Map();             % function page -> index in L
yolu = containers.Map();             % category page -> path
kuyruk = {};
for i = 1:numel(o.Kategori)
    yolu(o.Kategori{i}) = o.Kategori{i};
    kuyruk{end + 1} = o.Kategori{i}; %#ok<AGROW>
end
q = 0;
while q < numel(kuyruk)
    q = q + 1;
    sayfa = kuyruk{q};
    yol = yolu(sayfa);
    s = oku(fullfile(kok, [sayfa '.html']));
    if isempty(s)
        tani{end + 1} = sprintf('missing page: %s', sayfa); %#ok<AGROW>
        continue;
    end
    b = regexp(s, '<div[^>]*(id="doc_center_content"|class="[^"]*doc_center_content)', 'once');
    if ~isempty(b)
        s = s(b:end);
    end
    h = regexp(s, 'href="([^"#?]+)\.html', 'tokens');
    h = unique(cellfun(@(x) x{1}, h, 'UniformOutput', false), 'stable');
    nref = 0;
    cocuk = {};
    for k = 1:numel(h)
        t = regexprep(h{k}, '^(\./|\.\./matlab/)', '');
        if strncmp(t, 'ref/', 4)
            ad = t(5:end);
            if any(ad == '/') || isempty(ad), continue; end
            nref = nref + 1;
            p = ['ref/' ad '.html'];
            if ~isKey(fonk, p)
                L(end + 1) = struct('kategori', yol, 'ad', ad, 'cg', NaN, 'sayfa', p, 'kaynak', 1); %#ok<AGROW>
                fonk(p) = numel(L);
            end
        elseif ~any(t == '/') && ~any(t == ':') && ~isKey(yolu, t) && ...
                ~any(strcmp(t, ust)) && ...
                isempty(regexp(t, '^(index|examples|functionlist|release-notes|getting-started|referencelist)', 'once'))
            cocuk{end + 1} = t; %#ok<AGROW>
        end
    end
    % helptoc children come first; content links that are category pages
    % (they link to ref/ pages) are added after them
    tc = toc_cocuk(toc, sayfa);
    for k = 1:numel(tc)
        if ~isKey(yolu, tc{k}) && ~any(strcmp(tc{k}, ust))
            yolu(tc{k}) = [yol '>' tc{k}];
            kuyruk{end + 1} = tc{k}; %#ok<AGROW>
        end
    end
    for k = 1:numel(cocuk)
        t = cocuk{k};
        if ~isKey(yolu, t) && kategori_mi(fullfile(kok, [t '.html']))
            yolu(t) = [yol '>' t];
            kuyruk{end + 1} = t; %#ok<AGROW>
        end
    end
    tani{end + 1} = sprintf('page %-45s depth %d  ref links %d', sayfa, ...
        nnz(yol == '>'), nref); %#ok<AGROW>
end

% ---- capability of every function page ----------------------------------
for k = 1:numel(L)
    L(k).cg = cg_var(fullfile(kok, strrep(L(k).sayfa, '/', filesep)));
end

% ---- every ref page: capability and breadcrumb ------------------------
% A ref page whose breadcrumb (MATLAB > Language Fundamentals > ...) starts
% at one of the categories is added even when no category page links to
% it; the others with code generation are listed at the end.
diger = {};
nkirinti = 0;
nyeni = 0;
for k = 1:numel(L)
    L(k).kaynak = 1;                 % 1 category pages, 2 breadcrumb, 3 both
end
if o.Tum
    d = dir(fullfile(kok, 'ref', '*.html'));
    for k = 1:numel(d)
        p = ['ref/' d(k).name];
        s = oku(fullfile(kok, 'ref', d(k).name));
        if isempty(s), continue; end
        yol = kirinti(s, o.Kategori);
        if ~isempty(yol), nkirinti = nkirinti + 1; end
        if isKey(fonk, p)
            if ~isempty(yol), L(fonk(p)).kaynak = 3; end
            continue;
        end
        cg = double(~isempty(regexpi(s, 'C/C\+\+\s*Code\s*Generation', 'once')));
        ad = regexprep(d(k).name, '\.html$', '');
        if ~isempty(yol)
            L(end + 1) = struct('kategori', yol, 'ad', ad, 'cg', cg, 'sayfa', p, 'kaynak', 2); %#ok<AGROW>
            fonk(p) = numel(L);
            nyeni = nyeni + 1;
        elseif cg == 1
            diger{end + 1} = ad; %#ok<AGROW>
        end
    end
    tani{end + 1} = sprintf(['ref pages scanned: %d; with a breadcrumb into the categories: %d; ' ...
        'added from breadcrumbs only: %d; with code generation outside the categories: %d'], ...
        numel(d), nkirinti, nyeni, numel(diger));
end
yapi = belge_yapisi(kok, o.Kategori);

% ---- report -------------------------------------------------------------
odir = fullfile(fileparts(mfilename('fullpath')), 'out');
if ~exist(odir, 'dir')
    mkdir(odir);
end
fn = fullfile(odir, 'cg_listesi.txt');
fid = fopen(fn, 'w');
fprintf(fid, 'ip_cg_listesi v3  MATLAB %s  %s\n', version, datestr(now, 31));
kat = cellfun(@(x) strtok(x, '>'), {L.kategori}, 'UniformOutput', false);
for i = 1:numel(o.Kategori)
    m = strcmp(kat, o.Kategori{i});
    fprintf(fid, '%s: %d functions, %d with C/C++ Code Generation\n', o.Kategori{i}, ...
        nnz(m), nnz(m & [L.cg] == 1));
end
for i = 1:numel(o.Kategori)
    m = strcmp(kat, o.Kategori{i});
    fprintf(fid, '  %s with code generation by source: category pages only %d, breadcrumb only %d, both %d\n', ...
        o.Kategori{i}, nnz(m & [L.cg] == 1 & [L.kaynak] == 1), nnz(m & [L.cg] == 1 & [L.kaynak] == 2), ...
        nnz(m & [L.cg] == 1 & [L.kaynak] == 3));
end
fprintf(fid, '-- diagnostics\n');
fprintf(fid, '%s\n', tani{:});
fprintf(fid, '-- functions (cg, category path, name, source 1/2/3)\n');
if ~isempty(L)
    [~, j] = sortrows([{L.kategori}' {L.ad}']);
    for k = j(:)'
        fprintf(fid, '%d\t%s\t%s\t%d\n', L(k).cg, L(k).kategori, L(k).ad, L(k).kaynak);
    end
end
fprintf(fid, '-- other ref pages with C/C++ Code Generation\n');
fprintf(fid, '%s\n', diger{:});
fprintf(fid, '-- documentation structure (page names and link targets only)\n');
fprintf(fid, '%s\n', yapi{:});
fclose(fid);
save(fullfile(odir, 'cg_listesi.mat'), 'L', 'diger', 'tani', 'yapi');
fprintf('%d functions listed, %d with code generation: %s\n', numel(L), nnz([L.cg] == 1), fn);
end

% =========================================================================

function c = cg_var(f)
s = oku(f);
if isempty(s)
    c = -1;                          % page missing
else
    c = double(~isempty(regexpi(s, 'C/C\+\+\s*Code\s*Generation', 'once')));
end
end

function e = kategori_mi(f)
% category pages list functions: they link to ref/ pages
e = false;
s = oku(f);
if isempty(s), return; end
e = ~isempty(regexp(s, 'href="(\./)?ref/[^"]+\.html', 'once'));
end

function T = toc_agaci(f)
% helptoc.xml as a map page -> child category pages (in order)
T = containers.Map();
s = oku(f);
if isempty(s), return; end
tk = regexp(s, '<tocitem[\s>][^>]*>|<tocitem>|</tocitem>', 'match');
yigin = {''};
for k = 1:numel(tk)
    t = tk{k};
    if strncmp(t, '</', 2)
        if numel(yigin) > 1, yigin(end) = []; end
        continue;
    end
    g = regexp(t, 'target="([^"#?]+)\.html', 'tokens', 'once');
    if isempty(g)
        ad = '';
    else
        ad = regexprep(g{1}, '^(\./|\.\./matlab/)', '');
        if any(ad == '/') || any(ad == ':'), ad = ''; end   % ref/ and other folders
    end
    ana = yigin{end};
    if ~isempty(ad) && ~isempty(ana)
        if isKey(T, ana), c = T(ana); else, c = {}; end
        if ~any(strcmp(c, ad)), c{end + 1} = ad; end %#ok<AGROW>
        T(ana) = c;
    end
    if t(end - 1) ~= '/'
        if isempty(ad), ad = ana; end    % keep the nearest named parent
        yigin{end + 1} = ad; %#ok<AGROW>
    end
end
end

function n = fieldnames_safe(T)
n = keys(T);
end

function c = toc_cocuk(T, sayfa)
if isKey(T, sayfa), c = T(sayfa); else, c = {}; end
end

function u = ust_kategoriler(kok, T)
% children of the MATLAB landing page, from helptoc.xml or index.html
u = {};
r = {};
if isKey(T, 'index'), r = T('index'); end
if isempty(r)
    % first named level of helptoc: entries whose parent is the root
    k = keys(T);
    for i = 1:numel(k)
        if strcmp(k{i}, 'matlab_product_page') || strcmp(k{i}, 'documentation-center')
            r = T(k{i});
        end
    end
end
s = '';
if isempty(r), s = oku(fullfile(kok, 'index.html')); end
if ~isempty(s)
    h = regexp(s, 'href="([^"#?/:]+)\.html', 'tokens');
    r = [r, cellfun(@(x) x{1}, h, 'UniformOutput', false)];
end
u = unique(r);
end

function yol = kirinti(s, kat)
% category path of a ref page from its breadcrumb: the links to category
% pages (../<name>.html) in a breadcrumb element, or else before the title
yol = '';
b = regexp(s, '<(ol|ul|div|nav)[^>]*class="[^"]*breadcrumb[^"]*"[^>]*>.*?</\1>', 'match', 'once');
if isempty(b)
    h = regexp(s, '<h1', 'once');
    if isempty(h), return; end
    b = s(1:h);
end
t = regexp(b, 'href="(?:\.\./)+(?:matlab/)?([A-Za-z0-9_-]+)\.html', 'tokens');
t = cellfun(@(x) x{1}, t, 'UniformOutput', false);
i = find(ismember(t, kat), 1);
if isempty(i), return; end
t = t(i:end);
t = t(~ismember(t, {'index', 'documentation-center', 'referencelist', 'functionlist'}));
[~, j] = unique(t, 'stable');
yol = strjoin(t(sort(j)), '>');
end

function y = belge_yapisi(kok, kat)
% the structure of a few pages: link targets in order, no text
y = {};
f = dir(kok);
e = regexp({f(~[f.isdir]).name}, '\.(\w+)$', 'tokens', 'once');
e = e(~cellfun(@isempty, e));
e = cellfun(@(x) x{1}, e, 'UniformOutput', false);
[u, ~, j] = unique(e);
for i = 1:numel(u)
    y{end + 1} = sprintf('files *.%s in docroot/matlab: %d', u{i}, nnz(j == i)); %#ok<AGROW>
end
x = {f(~[f.isdir]).name};
x = x(~cellfun(@isempty, regexp(x, '\.(json|xml|js)$', 'once')));
y{end + 1} = ['data files: ' strjoin(x, ' ')];
sayfalar = [strcat(kat, '.html'), {'matrices-and-arrays.html', 'data-types.html', 'numeric-types.html', ...
    'ref/zeros.html', 'ref/int8.html', 'ref/strcat.html', 'ref/sin.html'}];
for i = 1:numel(sayfalar)
    s = oku(fullfile(kok, strrep(sayfalar{i}, '/', filesep)));
    if isempty(s)
        y{end + 1} = [sayfalar{i} ': missing']; %#ok<AGROW>
        continue;
    end
    h = regexp(s, '<h1', 'once');
    if isempty(h), h = 0; end
    a = regexp(s, 'href="([^"#?:]+)\.html', 'tokens');
    p = regexp(s, 'href="([^"#?:]+)\.html', 'start');
    a = cellfun(@(x) x{1}, a, 'UniformOutput', false);
    nref = nnz(strncmp(regexprep(a, '^(\./|\.\./matlab/)', ''), 'ref/', 4));
    b = ~isempty(regexp(s, 'class="[^"]*breadcrumb', 'once'));
    y{end + 1} = sprintf('%s: %d bytes, breadcrumb element %d, links %d (to ref/ %d), before title %d, jsondata %d', ...
        sayfalar{i}, numel(s), b, numel(a), nref, nnz(p < h), ...
        ~isempty(regexp(s, '\.json', 'once'))); %#ok<AGROW>
    c = a(~strncmp(regexprep(a, '^(\./|\.\./matlab/)', ''), 'ref/', 4));
    c = unique(c, 'stable');
    y{end + 1} = ['  category-like links: ' strjoin(c(1:min(end, 60)), ' ')]; %#ok<AGROW>
    y{end + 1} = ['  first links before title: ' strjoin(a(p < h & p > 0), ' ')]; %#ok<AGROW>
    j = regexp(s, '[\w./-]+\.json', 'match');
    if ~isempty(j)
        y{end + 1} = ['  json: ' strjoin(unique(j), ' ')]; %#ok<AGROW>
    end
end
end

function s = oku(f)
s = '';
if exist(f, 'file')
    fid = fopen(f, 'r', 'n', 'UTF-8');
    if fid > 0
        s = fread(fid, '*char')';
        fclose(fid);
    end
end
end

function L = ip_cg_listesi(varargin)
%IP_CG_LISTESI  List the functions of MATLAB documentation categories and
%   whether their reference page has the "C/C++ Code Generation" extended
%   capability, from the documentation installed with MATLAB (docroot).
%
%   L = ip_cg_listesi()
%   L = ip_cg_listesi('Kategori', {'language-fundamentals', 'mathematics'})
%
%   Starting from each category page (docroot/matlab/<kategori>.html), the
%   subcategory pages are followed and every function reference page
%   (matlab/ref/<name>.html) they link to is read. For each function the
%   list gives the category path, the name and:
%     cg = 1  the page lists C/C++ Code Generation
%     cg = 0  it does not
%   The list goes to matlab/code_generation/out/cg_listesi.txt (send this
%   file back) and cg_listesi.mat. It holds only MATLAB's own function and
%   category names.
%
%   Needs the documentation installed locally (Preferences > Help >
%   Documentation location: "Installed locally").

o = struct('Kategori', {{'language-fundamentals', 'mathematics'}});
for i = 1:2:numel(varargin)
    o.(varargin{i}) = varargin{i + 1};
end
if ischar(o.Kategori), o.Kategori = {o.Kategori}; end

kok = fullfile(docroot, 'matlab');
if ~exist(fullfile(kok, [o.Kategori{1} '.html']), 'file')
    error('ip_cg_listesi:doc', ['Category page not found under %s. Install the ' ...
        'documentation locally (Preferences > Help) and try again.'], kok);
end

L = struct('kategori', {}, 'ad', {}, 'cg', {}, 'sayfa', {});
gorulen = containers.Map();          % category pages already read
fonk = containers.Map();             % function page -> index in L
for i = 1:numel(o.Kategori)
    gez(o.Kategori{i}, o.Kategori{i}, 0);
end

% ---- capability of every function page ----------------------------------
for k = 1:numel(L)
    s = oku(fullfile(kok, strrep(L(k).sayfa, '/', filesep)));
    if isempty(s)
        L(k).cg = -1;                % page missing
    else
        L(k).cg = double(~isempty(regexpi(s, 'C/C\+\+\s*Code\s*Generation', 'once')));
    end
end

% ---- report -------------------------------------------------------------
odir = fullfile(fileparts(mfilename('fullpath')), 'out');
if ~exist(odir, 'dir')
    mkdir(odir);
end
fn = fullfile(odir, 'cg_listesi.txt');
fid = fopen(fn, 'w');
fprintf(fid, 'ip_cg_listesi  MATLAB %s  %s\n', version, datestr(now, 31));
kat = cellfun(@(x) strtok(x, '>'), {L.kategori}, 'UniformOutput', false);
for i = 1:numel(o.Kategori)
    m = strcmp(kat, o.Kategori{i});
    fprintf(fid, '%s: %d functions, %d with C/C++ Code Generation\n', o.Kategori{i}, ...
        nnz(m), nnz(m & [L.cg] == 1));
end
[~, j] = sortrows([{L.kategori}' {L.ad}']);
for k = j(:)'
    fprintf(fid, '%d\t%s\t%s\n', L(k).cg, L(k).kategori, L(k).ad);
end
fclose(fid);
save(fullfile(odir, 'cg_listesi.mat'), 'L');
fprintf('%d functions listed, %d with code generation: %s\n', numel(L), nnz([L.cg] == 1), fn);

    function gez(sayfa, yol, derinlik)
        % read a category page, record its function links, follow its
        % subcategory links (pages in docroot/matlab, not ref/)
        if isKey(gorulen, sayfa) || derinlik > 6
            return;
        end
        gorulen(sayfa) = true;
        s = oku(fullfile(kok, [sayfa '.html']));
        if isempty(s)
            return;
        end
        % only the main content, not the navigation of the whole product
        b = regexp(s, '<div[^>]*(id="doc_center_content"|class="[^"]*doc_center_content)', 'once');
        if ~isempty(b)
            s = s(b:end);
        end
        h = regexp(s, 'href="([^"#?]+)\.html', 'tokens');
        h = unique(cellfun(@(x) x{1}, h, 'UniformOutput', false), 'stable');
        for q = 1:numel(h)
            t = h{q};
            t = regexprep(t, '^(\./|\.\./matlab/)', '');
            if strncmp(t, 'ref/', 4)
                ad = regexprep(t(5:end), '\.html$', '');
                if any(ad == '/') || isempty(ad), continue; end
                p = ['ref/' ad '.html'];
                if ~isKey(fonk, p)
                    L(end + 1) = struct('kategori', yol, 'ad', ad, 'cg', NaN, 'sayfa', p); %#ok<AGROW>
                    fonk(p) = numel(L);
                end
            elseif ~any(t == '/') && ~any(t == ':') && ~strcmp(t, sayfa) && ...
                    ~any(strcmp(t, o.Kategori)) && ...
                    isempty(regexp(t, '^(index|examples|functionlist|release-notes|getting-started)', 'once'))
                % a subcategory page belongs to this category when it is
                % linked from its content and lies directly in matlab/
                if alt_kategori(t)
                    gez(t, [yol '>' t], derinlik + 1);
                end
            end
        end
    end

    function e = alt_kategori(t)
        % category pages list functions: they link to ref/ pages
        e = false;
        s2 = oku(fullfile(kok, [t '.html']));
        if isempty(s2), return; end
        e = ~isempty(regexp(s2, 'href="(\./)?ref/[^"]+\.html', 'once')) && ...
            ~isempty(regexpi(s2, '(Functions|Categories)', 'once'));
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

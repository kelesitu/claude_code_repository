function varargout = ip_ref_rasgele(kaynak, seed, cagri, varargin)
%IP_REF_RASGELE  Run random-number calls from a known generator state
%   (reference category 'rasgele'). The caller's global stream is
%   restored afterwards.
%
%   y = ip_ref_rasgele(gen, seed, fn, args...)
%       rng(seed, gen), then y = fn(args...); gen is an rng generator
%       name ('twister', 'philox', ...)
%   y = ip_ref_rasgele('varsayilan', [], fn, args...)   rng('default')
%   y = ip_ref_rasgele('akis', {RandStream args}, fn, args...)
%       s = RandStream(args{:}); y = fn(s, args...). A trailing pair
%       'Altakis', k sets s.Substream = k.
%   y = ip_ref_rasgele('akisc', {RandStream.create args}, fn, args...)
%   y = ip_ref_rasgele('eski', {rand args}, fn, args...)
%       legacy seeding rand(args{:}) (e.g. rand('twister', 5))
%   y = ip_ref_rasgele('eskin', {randn args}, fn, args...)
%   c = ip_ref_rasgele(..., 'dizi', call1, call2, ...)
%       several calls in a row, each a cell {fn, args...}; c is the cell
%       of their results
%   st = ip_ref_rasgele(..., 'durum', call1, call2, ...)
%       runs the calls and returns the generator's properties and State
%       (a uint64 State comes back as an N-by-2 [high low] double matrix)

eski = rng;
temizle = onCleanup(@() rng(eski)); %#ok<NASGU>
akis = [];
switch kaynak
    case 'varsayilan'
        rng('default');
    case {'akis', 'akisc'}
        a = seed;
        alt = [];
        if numel(a) >= 2 && ischar(a{end - 1}) && strcmp(a{end - 1}, 'Altakis')
            alt = a{end};
            a = a(1:end - 2);
        end
        if strcmp(kaynak, 'akis')
            akis = RandStream(a{:});
        else
            akis = RandStream.create(a{:});
        end
        if ~isempty(alt)
            akis.Substream = alt;
        end
    case 'eski'
        rand(seed{:});
    case 'eskin'
        randn(seed{:});
    otherwise
        rng(seed, kaynak);
end
switch cagri
    case 'dizi'
        r = cell(1, numel(varargin));
        for k = 1:numel(varargin)
            r{k} = cagir(akis, varargin{k});
        end
        varargout{1} = r;
    case 'durum'
        for k = 1:numel(varargin)
            cagir(akis, varargin{k});
        end
        varargout{1} = durum(akis);
    otherwise
        [varargout{1:max(1, nargout)}] = cagir(akis, [{cagri}, varargin]);
end
end

function varargout = cagir(akis, c)
fn = c{1};
if isempty(akis) || strcmp(fn, 'rng')
    [varargout{1:max(1, nargout)}] = feval(fn, c{2:end});
else
    [varargout{1:max(1, nargout)}] = feval(fn, akis, c{2:end});
end
end

function d = durum(akis)
if isempty(akis)
    akis = RandStream.getGlobalStream;
end
d = struct();
ad = {'Type', 'Seed', 'NumStreams', 'StreamIndex', 'Substream', 'NormalTransform', ...
    'FullPrecision', 'Antithetic', 'State'};
for k = 1:numel(ad)
    try
        v = akis.(ad{k});
        if isa(v, 'uint64') || isa(v, 'int64')
            % 64-bit words do not fit a double: high and low 32 bits
            u = typecast(v(:), 'uint64');
            v = [double(bitshift(u, -32)), double(bitand(u, uint64(4294967295)))];
        elseif isinteger(v)
            v = double(v);
        end
        d.(ad{k}) = v;
    catch
        d.(ad{k}) = [];
    end
end
end

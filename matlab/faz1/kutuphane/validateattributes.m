function validateattributes(A, classes, attributes, varargin)
%VALIDATEATTRIBUTES  Check the class and attributes of an array (mrt
%   library): validateattributes(A, classes, attributes[, funcName]
%   [, varName][, argIndex]) or (A, classes, attributes, argIndex).
%   Errors have the identifiers MATLAB:<id> or, with funcName,
%   MATLAB:<funcName>:<id>. NaN passes the sign and range checks
%   ('positive', '>', ...) as in MATLAB; 'nonnan' rejects it.
if nargin < 3
    error('MATLAB:minrhs', 'Not enough input arguments.');
end
fname = '';
vname = '';
idx = 0;
if numel(varargin) == 1 && isnumeric(varargin{1})
    idx = varargin{1};
else
    if numel(varargin) >= 1
        fname = varargin{1};
    end
    if numel(varargin) >= 2
        vname = varargin{2};
    end
    if numel(varargin) >= 3
        idx = varargin{3};
    end
    if numel(varargin) > 3
        error('MATLAB:maxrhs', 'Too many input arguments.');
    end
end
if ~(ischar(fname) || isempty(fname))
    error('MATLAB:validateattributes:invalidFunctionName', 'Function name must be a character vector.');
end
if ~(ischar(vname) || isempty(vname))
    error('MATLAB:validateattributes:invalidVariableName', 'Variable name must be a character vector.');
end
if ~(isnumeric(idx) && isscalar(idx) && idx >= 0 && idx == fix(idx))
    error('MATLAB:validateattributes:badArgPosition', 'Argument position must be a positive integer.');
end
if ischar(classes)
    classes = {classes};
end
if ~iscell(classes)
    error('MATLAB:validateattributes:badClassList', 'Classes must be a cell array of character vectors.');
end
if ~iscell(attributes)
    error('MATLAB:validateattributes:badAttributeList', 'Attributes must be a cell array.');
end

% the name of the checked value in messages
if idx > 0 && ~isempty(vname)
    desc = sprintf('input number %d, %s,', idx, vname);
elseif idx > 0
    desc = sprintf('input number %d', idx);
elseif ~isempty(vname)
    desc = vname;
else
    desc = 'input';
end
if isempty(fname)
    pre = 'MATLAB:';
else
    pre = ['MATLAB:' fname ':'];
end

% --- class ------------------------------------------------------------------
% (R2019b: an empty list accepts no class either)
ok = false;
for k = 1:numel(classes)
    % in R2019b only 'numeric' is a group; 'float' and 'integer' are
    % plain names that no class has
    if ~any(strcmp(classes{k}, {'integer', 'float'})) && isa(A, classes{k})
        ok = true;
    end
end
if ~ok
    lst = classes(:).';
    num = strcmp(lst, 'numeric');
    if any(num)
        % MATLAB lists the numeric classes and leaves out the actual one
        lst = [lst(1:find(num, 1) - 1), {'double', 'single', 'uint8', 'uint16', ...
            'uint32', 'uint64', 'int8', 'int16', 'int32', 'int64'}, lst(find(num, 1) + 1:end)];
        lst = lst(~strcmp(lst, 'numeric'));
        error([pre 'invalidType'], 'Expected %s to be one of these types:\n\n%s', ...
            desc, strjoin(lst, ', '));
    end
    % (the list may be empty: sprintf would drop an empty argument)
    error([pre 'invalidType'], '%s', ['Expected ' desc ' to be one of these types:' char([10 10]) ...
        strjoin(lst, ', ') char([10 10]) 'Instead its type was ' class(A) '.']);
end

% --- attributes ---------------------------------------------------------------
k = 1;
na = numel(attributes);
while k <= na
    at = attributes{k};
    if ~ischar(at)
        error('MATLAB:validateattributes:badAttributeName', 'Attribute names must be character vectors.');
    end
    at = lower(at);
    val = [];
    if any(strcmp(at, {'size', 'numel', 'ncols', 'nrows', 'ndims', '>', '>=', '<', '<='}))
        if k == na
            error('MATLAB:validateattributes:missingValue', 'Attribute %s needs a value.', at);
        end
        val = attributes{k + 1};
        k = k + 2;
    else
        k = k + 1;
    end
    id = '';
    msg = '';
    switch at
        case '2d'
            if ndims(A) ~= 2
                id = 'expected2D';
                msg = 'to be two-dimensional';
            end
        case '3d'
            if ndims(A) > 3
                id = 'expected3D';
                msg = 'to be three-dimensional';
            end
        case 'column'
            if ~iscolumn(A)
                id = 'expectedColumn';
                msg = 'to be a column vector';
            end
        case 'row'
            if ~isrow(A)
                id = 'expectedRow';
                msg = 'to be a row vector';
            end
        case 'scalar'
            if ~isscalar(A)
                id = 'expectedScalar';
                msg = 'to be a scalar';
            end
        case 'scalartext'
            if ~(ischar(A) && (isrow(A) || isempty(A)))
                id = 'expectedScalartext';
                msg = 'to be a character vector or string scalar';
            end
        case 'vector'
            if ~isvector(A)
                id = 'expectedVector';
                msg = 'to be a vector';
            end
        case 'square'
            if ~(ismatrix(A) && size(A, 1) == size(A, 2))
                id = 'expectedSquare';
                msg = 'to be a square matrix';
            end
        case 'nonempty'
            if isempty(A)
                id = 'expectedNonempty';
                msg = 'to be nonempty';
            end
        case 'nonsparse'
        case 'binary'
            if ~all(A(:) == 0 | A(:) == 1)
                id = 'expectedBinary';
                msg = 'to be binary';
            end
        case 'even'
            if ~all(isfinite(A(:)) & mod(A(:), 2) == 0)
                id = 'expectedEven';
                msg = 'to be even';
            end
        case 'odd'
            if ~all(isfinite(A(:)) & mod(A(:), 2) == 1)
                id = 'expectedOdd';
                msg = 'to be odd';
            end
        case 'integer'
            if ~all(isfinite(A(:)) & A(:) == fix(A(:)))
                id = 'expectedInteger';
                msg = 'to be integer-valued';
            end
        case 'real'
            if ~isreal(A)
                id = 'expectedReal';
                msg = 'to be real';
            end
        case 'finite'
            if ~all(isfinite(A(:)))
                id = 'expectedFinite';
                msg = 'to be finite';
            end
        case 'nonnan'
            if any(isnan(A(:)))
                id = 'expectedNonNaN';
                msg = 'to be non-NaN';
            end
        case 'nonnegative'
            if any(A(:) < 0)
                id = 'expectedNonnegative';
                msg = 'to be nonnegative';
            end
        case 'nonzero'
            if any(A(:) == 0)
                id = 'expectedNonZero';
                msg = 'to be nonzero';
            end
        case 'positive'
            if any(A(:) <= 0)
                id = 'expectedPositive';
                msg = 'to be positive';
            end
        case {'increasing', 'decreasing', 'nondecreasing', 'nonincreasing'}
            if isvector(A)
                d = diff(A(:));
            else
                d = diff(A, 1, 1);
            end
            switch at
                case 'increasing'
                    bad = any(d(:) <= 0);
                    id = 'expectedIncreasing';
                case 'decreasing'
                    bad = any(d(:) >= 0);
                    id = 'expectedDecreasing';
                case 'nondecreasing'
                    bad = any(d(:) < 0);
                    id = 'expectedNondecreasing';
                otherwise
                    bad = any(d(:) > 0);
                    id = 'expectedNonincreasing';
            end
            if bad || any(isnan(A(:)))
                if strcmp(at, 'increasing') || strcmp(at, 'decreasing')
                    msg = ['to be strictly ' at];
                elseif strcmp(at, 'nondecreasing')
                    msg = 'to be monotonically increasing';
                else
                    msg = 'to be monotonically decreasing';
                end
            else
                id = '';
            end
        case 'diag'
            if ~(ismatrix(A) && isdiag(A))
                id = 'expectedDiag';
                msg = 'to be a diagonal matrix';
            end
        case 'size'
            sA = size(A);
            sz = val(:).';
            bad = numel(sA) > numel(sz);
            if ~bad
                sA = [sA, ones(1, numel(sz) - numel(sA))];
                bad = any(~isnan(sz) & sz ~= sA);
            end
            if bad
                error([pre 'incorrectSize'], 'Expected %s to be of size %s, but it is of size %s.', ...
                    desc, boyut(val), boyut(size(A)));
            end
        case 'numel'
            if numel(A) ~= val
                error([pre 'incorrectNumel'], ...
                    'Expected %s to be an array with number of elements equal to %d.', desc, val);
            end
        case 'ncols'
            if size(A, 2) ~= val
                error([pre 'incorrectNumcols'], ...
                    'Expected %s to be an array with number of columns equal to %d.', desc, val);
            end
        case 'nrows'
            if size(A, 1) ~= val
                error([pre 'incorrectNumrows'], ...
                    'Expected %s to be an array with number of rows equal to %d.', desc, val);
            end
        case 'ndims'
            if ndims(A) ~= val
                error([pre 'incorrectNumdims'], ...
                    'Expected %s to be an array with number of dimensions equal to %d.', desc, val);
            end
        case {'>', '>=', '<', '<='}
            switch at
                case '>'
                    bad = any(A(:) <= val);
                    id = 'notGreater';
                case '>='
                    bad = any(A(:) < val);
                    id = 'notGreaterEqual';
                case '<'
                    bad = any(A(:) >= val);
                    id = 'notLess';
                otherwise
                    bad = any(A(:) > val);
                    id = 'notLessEqual';
            end
            if bad
                error([pre id], 'Expected %s to be an array with all of the values %s %s.', ...
                    desc, at, sprintf('%g', val));
            end
            id = '';
        otherwise
            % R2019b warns and goes on
            warning('MATLAB:validateattributes:attributeNotFound', ...
                'Attribute ''%s'' is not a valid attribute.', at);
            id = '';
    end
    if ~isempty(id)
        error([pre id], 'Expected %s %s.', desc, msg);
    end
end
end

function s = boyut(sz)
% 2x3, with M, N, P, ... for the NaN (any size) entries (MATLAB: 2xM)
s = '';
harf = 'MNPQRSTUVW';
nh = 0;
for k = 1:numel(sz)
    if isnan(sz(k))
        nh = nh + 1;
        t = harf(min(nh, numel(harf)));
    else
        t = sprintf('%d', sz(k));
    end
    if k > 1
        s = [s 'x']; %#ok<AGROW>
    end
    s = [s t]; %#ok<AGROW>
end
end

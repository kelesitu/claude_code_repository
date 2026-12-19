/*
 * mrt_mlbuiltin.h - the functions of the C library that MATLAB builds in
 * (exist(name) == 5 in R2019b, ip_ref_run('temel4')). A call to one of them
 * with too many outputs or inputs fails with MATLAB:maxlhs / MATLAB:maxrhs;
 * the .m functions of MATLAB give MATLAB:TooManyOutputs / TooManyInputs.
 * Sorted by strcmp.
 */
static const char *const MRT_MLBUILTIN[] = {
    "Inf", "NaN", "abs", "accumarray", "acos", "acosd", "acosh", "all", "and",
    "any", "arrayfun", "asin", "asind", "asinh", "assert", "atan", "atan2",
    "atand", "atanh", "balance", "bandwidth", "betainc", "betaincinv",
    "bitand", "bitcmp", "bitget", "bitor", "bitset", "bitshift", "bitxor",
    "bsxfun", "cast", "cat", "ceil", "cell", "cell2struct", "cellfun", "char",
    "chol", "circshift", "class", "colon", "complex", "conj", "contains",
    "conv2", "cos", "cosd", "cosh", "cospi", "cot", "csc", "ctranspose",
    "cummax", "cummin", "cumprod", "cumsum", "deblank", "det", "diag", "diff",
    "disp", "display", "double", "eig", "endsWith", "eps", "eq", "erf",
    "erfc", "erfcinv", "erfcx", "erfinv", "error", "exp", "expm1", "eye",
    "false", "feval", "fft", "fftn", "fieldnames", "filter", "find", "fix",
    "flintmax", "flip", "floor", "fprintf", "full", "func2str", "gamma",
    "gammainc", "gammaincinv", "gammaln", "ge", "get", "gt", "hess",
    "horzcat", "hypot", "ifft", "ifftn", "imag", "inf", "int16", "int32",
    "int64", "int8", "inv", "isa", "iscell", "iscellstr", "ischar",
    "iscolumn", "isempty", "isequal", "isequaln", "isfield", "isfinite",
    "isfloat", "isinf", "isinteger", "isletter", "islogical", "ismatrix",
    "isnan", "isnumeric", "isobject", "isreal", "isrow", "isscalar",
    "issorted", "isspace", "isstring", "isstrprop", "isstruct", "isvector",
    "lastwarn", "ldivide", "le", "length", "linsolve", "log", "log10",
    "log1p", "log2", "logical", "lower", "lt", "lu", "max", "maxk", "min",
    "mink", "minus", "mldivide", "mod", "mrdivide", "mtimes", "nan", "ndims",
    "ne", "nnz", "nonzeros", "norm", "not", "numel", "ones", "or", "pause",
    "permute", "pi", "plus", "pow2", "power", "prod", "properties", "psi",
    "qr", "rand", "randi", "randn", "randperm", "rcond", "rdivide", "real",
    "realmax", "realmin", "regexp", "regexpi", "regexprep", "regexptranslate",
    "rem", "repelem", "repmat", "reshape", "rethrow", "round", "schur", "sec",
    "set", "sign", "sin", "sind", "single", "sinh", "sinpi", "size", "sort",
    "sprintf", "sqrt", "startsWith", "str2func", "strcmp", "strcmpi",
    "strfind", "strncmp", "strncmpi", "strrep", "strtrim", "struct",
    "struct2cell", "structfun", "subsasgn", "subsref", "sum", "svd", "tan",
    "tand", "tanh", "tic", "times", "toc", "transpose", "tril", "triu",
    "true", "typecast", "uint16", "uint32", "uint64", "uint8", "uminus",
    "uplus", "upper", "vecnorm", "vertcat", "warning", "xor", "zeros",
};

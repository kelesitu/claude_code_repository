function cases = ip_ref_cases_donustur()
%IP_REF_CASES_DONUSTUR  Faz1 step 4: the converter's test functions
%   (tests/m/conv/cv_*.m) run in MATLAB. The same calls are run on the C
%   code the converter makes from those files and the results compared.
%   The test functions cover the language: indexing and end, deletion,
%   loops, if/switch/while, try/catch, cells, structs, comma-separated
%   lists, anonymous functions and closures, local functions, recursion,
%   varargin/varargout, nargin/nargout, error identifiers. cv_yokla asks
%   one language rule per case (loops over empty values, switch matching,
%   conditions, cs-lists, func2str, error formatting, parsing).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'tests', 'm', 'conv'));
C = ip_ref_donustur_list();
cases = cell(1, size(C, 1));
for k = 1:size(C, 1)
    cases{k} = ip_ref_eval(['donustur/' C{k, 1}], C{k, 2}, C{k, 3}, C{k, 4});
end
cases = [cases{:}];
end

function [names, prop] = ctrl_props(cls, name)
%CTRL_PROPS  (mrt) public properties of a model class.
%
%   names = ctrl_props(cls)               the property names of class cls
%   [names, prop] = ctrl_props(cls, name) also the property name matches:
%                   the same name in any case, else a unique abbreviation;
%                   tf also takes num / den, zpk z / p / k, ss a ... e.
%                   An unknown name errors as MATLAB does.
%
%   Part of the Control glue (mrt_ctrlglue.c).

io = {'InputDelay'; 'OutputDelay'; 'Ts'; 'TimeUnit'; 'InputName'; 'InputUnit'; ...
    'InputGroup'; 'OutputName'; 'OutputUnit'; 'OutputGroup'; 'Notes'; 'UserData'; ...
    'Name'; 'SamplingGrid'};
switch cls
    case 'ss'
        names = [{'A'; 'B'; 'C'; 'D'; 'E'; 'Scaled'; 'StateName'; 'StateUnit'; ...
            'InternalDelay'}; io];
    case 'tf'
        names = [{'Numerator'; 'Denominator'; 'Variable'; 'IODelay'}; io];
    case 'zpk'
        names = [{'Z'; 'P'; 'K'; 'DisplayFormat'; 'Variable'; 'IODelay'}; io];
    case 'genss'
        names = [{'A'; 'B'; 'C'; 'D'; 'E'; 'StateName'; 'StateUnit'; 'Blocks'; 'InternalDelay'}; io];
    case 'uss'
        names = [{'NominalValue'; 'Uncertainty'; 'A'; 'B'; 'C'; 'D'; 'E'; 'StateName'; ...
            'StateUnit'; 'Blocks'; 'InternalDelay'}; io];
    case 'frd'
        names = [{'Frequency'; 'ResponseData'; 'FrequencyUnit'; 'IODelay'}; io];
    case 'tunableGain'
        names = {'Gain'; 'Ts'; 'TimeUnit'; 'InputName'; 'InputUnit'; 'InputGroup'; ...
            'OutputName'; 'OutputUnit'; 'OutputGroup'; 'Notes'; 'UserData'; 'Name'};
    case 'AnalysisPoint'
        names = {'Location'; 'Open'; 'Ts'; 'TimeUnit'; 'InputName'; 'InputUnit'; ...
            'InputGroup'; 'OutputName'; 'OutputUnit'; 'OutputGroup'; 'Notes'; 'UserData'; 'Name'};
    case 'ultidyn'
        names = {'Type'; 'Bound'; 'SampleStateDimension'; 'SampleMaxFrequency'; 'Ts'; ...
            'TimeUnit'; 'InputName'; 'InputUnit'; 'InputGroup'; 'OutputName'; 'OutputUnit'; ...
            'OutputGroup'; 'Notes'; 'UserData'; 'Name'};
    case 'realp'
        names = {'Name'; 'Value'; 'Minimum'; 'Maximum'; 'Free'; 'Scale'; 'Info'};
    otherwise
        names = cell(0, 1);
end
if nargin < 2
    return;
end
alias = {};
switch cls
    case 'tf'
        alias = {'num', 'Numerator'; 'den', 'Denominator'};
end
prop = '';
k = find(strcmpi(names, name), 1);
if ~isempty(k)
    prop = names{k};
    return;
end
if ~isempty(alias)
    k = find(strcmpi(alias(:, 1), name), 1);
    if ~isempty(k)
        prop = alias{k, 2};
        return;
    end
end
k = find(strncmpi(names, name, numel(name)));
if numel(k) == 1 && ~isempty(name)
    prop = names{k};
    return;
end
error('MATLAB:noSuchMethodOrField', ...
    'Unrecognized method, property, or field ''%s'' for class ''%s''.', name, cls);
end

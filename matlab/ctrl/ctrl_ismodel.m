function tf = ctrl_ismodel(x)
%CTRL_ISMODEL  true for the model classes handled by ctrl_pack.
tf = any(strcmp(class(x), {'ss', 'tf', 'zpk', 'genss', 'uss', ...
    'tunableGain', 'AnalysisPoint', 'ultidyn'}));
end

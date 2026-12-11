function [T, nm, K2, H] = cc_model_gc(G, K)
%CC_MODEL_GC  Test of models as inputs and outputs (MEX boundary): a
%   plant G and a tunableGain K from MATLAB; models returned.
T = feedback(G * K, 1);
T.OutputName = 'y';
nm = {T.InputName, T.OutputName, class(T), size(T)};
K2 = K;
K2.Gain.Value = 2 * K.Gain.Value;
H = {getValue(T), zpk(G), ss(G)};
end

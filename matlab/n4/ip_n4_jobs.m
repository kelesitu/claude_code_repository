function jobs = ip_n4_jobs()
%IP_N4_JOBS  Fixed set of ctrl_mex calls for the parfor and timing tests.
%
%   jobs(k).name : short label
%   jobs(k).args : {op, packed operands...} for ctrl_mex(jobs(k).args{:})
%   jobs(k).ml   : the same operation in MATLAB (function handle), [] if
%                  there is no direct MATLAB counterpart
%
%   Random systems with a fixed seed (ip_ref_r* helpers), nothing else.

rng(4242, 'twister');
jobs = struct('name', {}, 'args', {}, 'ml', {});

G3 = ip_ref_rtf(2, 2, 3, 0);                 % 2x2 tf, order-3 entries
Z4 = ip_ref_rzpk(1, 1, 4, 2, 0);             % SISO zpk
S6 = ip_ref_rss(6, 2, 2, 0);                 % 6 states
S4d = ip_ref_rss(4, 1, 1, 0.1);              % discrete
F2 = ip_ref_rss(2, 2, 2, 0);
Ti = tf([1 2 3 4], [1 5 6]);                 % improper -> descriptor
Sc = ss(tf([1 3 2], [1 6 11 6]));            % pole-zero cancellations

pG3 = ctrl_pack(G3); pZ4 = ctrl_pack(Z4); pS6 = ctrl_pack(S6);
pS4d = ctrl_pack(S4d); pF2 = ctrl_pack(F2); pTi = ctrl_pack(Ti); pSc = ctrl_pack(Sc);

jobs = add(jobs, 'ss(tf 2x2)', {'ss', pG3}, @() ss(G3));
jobs = add(jobs, 'ss(zpk)', {'ss', pZ4}, @() ss(Z4));
jobs = add(jobs, 'zpk(ss 6)', {'zpk', pS6}, @() zpk(S6));
jobs = add(jobs, 'tf(ss 6)', {'tf', pS6}, @() tf(S6));
jobs = add(jobs, 'tf(zpk)', {'tf', pZ4}, @() tf(Z4));
jobs = add(jobs, 'feedback ss', {'feedback', pS6, pF2}, @() feedback(S6, F2));
jobs = add(jobs, 'mtimes tf*ss', {'mtimes', pG3, pS6}, @() G3 * S6);
jobs = add(jobs, 'plus zpk+zpk', {'plus', pZ4, pZ4}, @() Z4 + Z4);
jobs = add(jobs, 'inv ss (disc.)', {'inv', ctrl_pack(S4d + 1)}, []);
jobs = add(jobs, 'minreal ss', {'minreal', pSc}, @() minreal(Sc, [], false));
jobs = add(jobs, 'ss(improper tf)', {'ss', pTi}, @() ss(Ti));
jobs = add(jobs, 'freqresp 200 pt', {'freqresp', pS6, logspace(-2, 3, 200)}, ...
    @() freqresp(S6, logspace(-2, 3, 200)));
jobs = add(jobs, 'freqresp disc.', {'freqresp', pS4d, logspace(-2, 1.4, 200)}, ...
    @() freqresp(S4d, logspace(-2, 1.4, 200)));

% connect with a tunable gain and an analysis point (plan resolved once,
% as the converter will do)
P = ip_ref_rss(3, 1, 1, 0);
P.InputName = 'u';
P.OutputName = 'y';
K = tunableGain('K', 1, 1);
K.Gain.Value = 2.5;
K.InputName = 'e';
K.OutputName = 'u';
Sum = sumblk('e = r - y');
[Pk, nv, in_src, out_src] = ctrl_connect_plan({P, K, Sum, 'r', 'y', 'u'});
jobs = add(jobs, 'connect + AP', {'connect', Pk, nv, in_src, out_src, 1}, ...
    @() connect(P, K, Sum, 'r', 'y', 'u'));
T = connect(P, K, Sum, 'r', 'y');
pT = ctrl_pack(T);
jobs = add(jobs, 'getValue genss', {'getValue', pT}, @() getValue(T));
jobs = add(jobs, 'setBlockValue', {'setBlockValue', pT, 1, 4}, ...
    @() setBlockValue(T, 'K', 4));

% uncertain feedback
D1 = ultidyn('d1', [1 1]);
U = feedback(P * (1 + 0.2 * D1), 1);
pU = ctrl_pack(U);
jobs = add(jobs, 'NominalValue uss', {'nominal', pU}, @() U.NominalValue);

% robust (rows 66-70): stable loops
Mm = complex(randn(4), randn(4));
jobs = add(jobs, 'mussv 4x4', {'mussv', Mm, ones(4, 2), ''}, @() mussv(Mm, ones(4, 2)));
Pr = tf(1, [1 2 3 1]);
Cr = tf([2 1], [1 0.5]);
Lr = Pr * Cr;
Pm = ss([-1 0.3; 0.2 -2], eye(2), [1 0.5; 0 1], 0);
Cm = ss(-3, [1 1], [1; 0.4], [0.5 0; 0.1 0.6]);
Lm = Pm * Cm;
pPm = ctrl_pack(Pm);
pCm = ctrl_pack(Cm);
jobs = add(jobs, 'loopsens 2x2', {'loopsens', pPm, pCm}, @() loopsens(Pm, Cm));
jobs = add(jobs, 'diskmargin SISO', {'diskmargin', ctrl_pack(Lr), 0}, @() diskmargin(Lr));
jobs = add(jobs, 'diskmargin 2x2', {'diskmargin', ctrl_pack(Lm), 0}, @() dm2(Lm));
jobs = add(jobs, 'diskmargin(P,C) 2x2', {'diskmargin_io', pPm, pCm, 0}, @() diskmargin(Pm, Cm));
D2 = ultidyn('d2', [1 1]);
Tu = feedback(Pr * (1 + 0.5 * D2) * Cr, 1);
jobs = add(jobs, 'robstab uss', {'robstab', ctrl_pack(Tu), 1}, @() rs2(Tu));
end

function MM = dm2(L)
% both diskmargin outputs, as ctrl_mex computes them
[~, MM] = diskmargin(L);
end

function w = rs2(T)
% stabmarg and wcu, as ctrl_mex computes them (no report)
[~, w] = robstab(T);
end

function jobs = add(jobs, name, args, ml)
jobs(end+1) = struct('name', name, 'args', {args}, 'ml', ml);
end

function cases = ip_ref_cases_rasgele3()
%IP_REF_CASES_RASGELE3  Faz1 follow-up of 'rasgele2': long randn runs on
%   the legacy 'v5normal' generator. Its randn is a 64-layer Ziggurat whose
%   rare slow path (about 1 draw in 60) needs many samples to pin down;
%   each case is randn(1, 100000) after rng(seed, 'v5normal'), plus the
%   generator State after the run.
L = {};
L = ip_ref_section(L, 'rasgele3/v5normal', @() sec_v5normal());
cases = [L{:}];
end

function L = ev(L, id, args)
L{end + 1} = ip_ref_eval(['rasgele3/' id], 'ip_ref_rasgele', args, 1);
end

function L = sec_v5normal()
L = {};
for s = [0 1 2 3 7 42 1000 12345]
    id = sprintf('v5normal/%d', s);
    L = ev(L, [id '_randn'], {'v5normal', s, 'randn', 1, 100000}); %#ok<AGROW>
    L = ev(L, [id '_durum'], {'v5normal', s, 'durum', {'randn', 1, 100000}}); %#ok<AGROW>
end
end

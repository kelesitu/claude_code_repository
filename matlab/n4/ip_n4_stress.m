function S = ip_n4_stress(nrep, useParallel)
%IP_N4_STRESS  Run the ip_n4_jobs calls many times, on parfor workers, and
%   compare every result bit for bit with a serial run.
%
%   S = ip_n4_stress(nrep, useParallel)
%
%   S.n          number of calls
%   S.same       results bitwise identical to the serial reference
%   S.repeat     the two calls inside one iteration bitwise identical
%   S.maxdiff    largest relative difference to the serial reference
%   S.errors     calls that raised an error (messages)
%   S.perjob     per job: name, bitwise identical count, max difference

if nargin < 1
    nrep = 20;
end
if nargin < 2
    useParallel = true;
end
jobs = ip_n4_jobs();
nj = numel(jobs);
R0 = cell(1, nj);
for j = 1:nj
    R0{j} = ctrl_mex(jobs(j).args{:});
end
N = nrep * nj;
same = false(1, N);
rep = false(1, N);
dif = zeros(1, N);
err = cell(1, N);
args = {jobs.args};
if useParallel
    parfor k = 1:N
        j = mod(k - 1, nj) + 1;
        [same(k), rep(k), dif(k), err{k}] = one(args{j}, R0{j});
    end
else
    for k = 1:N
        j = mod(k - 1, nj) + 1;
        [same(k), rep(k), dif(k), err{k}] = one(args{j}, R0{j});
    end
end
S = struct('n', N, 'same', sum(same), 'repeat', sum(rep), 'maxdiff', max(dif), ...
    'errors', {err(~cellfun(@isempty, err))}, 'parallel', useParallel);
S.perjob = struct('name', {jobs.name}, 'same', 0, 'maxdiff', 0);
for j = 1:nj
    idx = j:nj:N;
    S.perjob(j).same = sum(same(idx));
    S.perjob(j).maxdiff = max(dif(idx));
end
end

function [same, rep, dif, msg] = one(args, R0)
same = false;
rep = false;
dif = inf;
msg = '';
try
    R1 = ctrl_mex(args{:});
    R2 = ctrl_mex(args{:});
    same = isequaln(R1, R0);
    rep = isequaln(R1, R2);
    dif = ip_n4_diff(R1, R0);
catch e
    msg = e.message;
end
end

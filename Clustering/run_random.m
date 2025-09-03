function CH_idx = run_random(nodes, nbCH)
% Random selection of CHs

N = length(nodes);
CH_idx = randperm(N, nbCH);
end
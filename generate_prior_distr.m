function initialisation = generate_prior_distr(param, trajectories)
M=param.n_of_node;
initialisation.cov = zeros(6,6,M);
initialisation.mean = zeros(6,M);
for m=1:M
    initialisation.cov(:,:,m) = [[10 0 0 0 0 0];[0 10 0 0 0 0];
        [0 0 1 0 0 0];[0 0 0 1 0 0];[0 0 0 0 1e-4 0];[0 0 0 0 0 1e-4]];
    initialisation.mean(:,m) = [trajectories(1,m,1) + randn * sqrt(initialisation.cov(1,1,m));trajectories(2,m,1) + randn * sqrt(initialisation.cov(2,2,m)); trajectories(3,m,1) + randn * sqrt(initialisation.cov(3,3,m));trajectories(4,m,1) + randn * sqrt(initialisation.cov(4,4,m));trajectories(5,m,1) + randn * sqrt(initialisation.cov(5,5,m));trajectories(6,m,1) + randn * sqrt(initialisation.cov(6,6,m))];
    
end
end

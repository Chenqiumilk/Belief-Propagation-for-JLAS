close all
param.anchor=[0,50;50,100;50,0;100,50];
param.speed_light = 3*(10^8);
param.alpha=0.01;
param.beta=2;
scatter(param.anchor(:,1),param.anchor(:,2));
hold on
param.node_ini=[25,75;25,25;50,50;50,50;50,50;50,50;75,75;75,25];
param.n_of_node = length(param.node_ini(:,1));
scatter(param.node_ini(:,1),param.node_ini(:,2),'*');
param.time_steps=100;
param.destinations=[50,50;50,50;25,75;25,25;75,75;75,25;50,50;50,50];
param.T=0.2;
param.n_of_iter=2;
param.driving_noise=[0.6,10^(-2)];
param.measurement_noise = 10^(-9);

%Generate trajectories
trajectories = generate_trajectory(param);

%Obtain topology 
topology = obtain_topology(param, trajectories);

%Generate measurements
measurements = generate_measurements(param,trajectories,topology);

%Initialization of the prior distribution
initialisation = generate_prior_distr(param,trajectories);

%Perform Belief Propagation

result = belief_propagation_sequential_state_stacking(param, trajectories, topology, measurements,initialisation);
%plot rmses

a = plot_rmses(result, trajectories);
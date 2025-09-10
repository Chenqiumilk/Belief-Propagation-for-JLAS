close all
clear
param.anchor=[0,50;50,100;50,0;100,50];
% param.anchor=[-50,50;50,150;50,-50;150,50];
param.speed_light = 3*(10^8);
param.alpha=0.01;
param.beta=2;

% param.node_ini=[0,100;0,0;50,50;50,50;50,50;50,50;100,100;100,0];
param.node_ini=[25,75;25,25;50,50;50,50;50,50;50,50;75,75;75,25];
param.n_of_node = length(param.node_ini(:,1));

param.time_steps=100;
% param.destinations=[50,50;50,50;0,100;0,0;100,100;100,0;50,50;50,50];
param.destinations=[50,50;50,50;25,75;25,25;75,75;75,25;50,50;50,50];
param.T=0.2;
param.n_of_iter=2;
param.driving_noise=[0.5,10^(-9)];
param.measurement_noise = 10^(-9);
param.tt=1;
% a=plot_fig3(param);
% state=zeros(6,8,param.time_steps+1,param.tt);
% rm=zeros(param.time_steps+1,8,param.tt);
rmses.mean_po=zeros(101,param.tt);
rmses.mean_ve=zeros(101,param.tt);
rmses.mean_clk_skew=zeros(101,param.tt);
rmses.mean_clk_offset=zeros(101,param.tt);
rmses.mean_po1=zeros(101,param.tt);
rmses.mean_ve1=zeros(101,param.tt);
rmses.mean_clk_skew1=zeros(101,param.tt);
rmses.mean_clk_offset1=zeros(101,param.tt);
delta_t=zeros(param.tt,1);
delta_t1=zeros(param.tt,1);

for ii=1:param.tt
    ii
    param.speed_light = 3*(10^8);
    %Generate trajectories
    trajectories = generate_trajectory(param);
    

    %Obtain topology 
    topology = obtain_topology(param, trajectories);

    %Generate measurements
    measurements = generate_measurements(param,trajectories,topology);

    %Initialization of the prior distribution
    initialisation = generate_prior_distr(param,trajectories);
    
%     %CRLB calculation
%     [J, CRLB] = crlb_cal1(trajectories,param, topology);
%     %Perform Belief Propagation
    tic;
    result = belief_propagation_sequential_state_stacking(param, trajectories, topology, measurements,initialisation);
    toc;
    delta_t(ii)=toc
    param.speed_light=3*10^5;
    measurements = generate_measurements(param,trajectories,topology);
    tic;
    result1 = belief_propagation(param,trajectories, topology, measurements, initialisation);
    delta_t1(ii)=toc
    [rmses.mean_po(:,ii),rmses.mean_ve(:,ii),rmses.mean_clk_skew(:,ii),rmses.mean_clk_offset(:,ii),rmses.mean_po1(:,ii),rmses.mean_ve1(:,ii),rmses.mean_clk_skew1(:,ii),rmses.mean_clk_offset1(:,ii)]=rmses_cal(result,result1,trajectories);

    if any(abs(rmses.mean_po(:,ii)) < 1e-8)
        rmses.mean_po(:,ii)=zeros(size(rmses.mean_po(:,ii)));
        rmses.mean_ve(:,ii)=zeros(size(rmses.mean_ve(:,ii)));
        rmses.mean_clk_skew(:,ii)=zeros(size(rmses.mean_clk_skew(:,ii)));
        rmses.mean_clk_offset(:,ii)=zeros(size(rmses.mean_clk_offset(:,ii)));
        continue;
    end
    
    if rmses.mean_po(end,ii)>2
        rmses.mean_po(:,ii)=zeros(size(rmses.mean_po(:,ii)));
        rmses.mean_ve(:,ii)=zeros(size(rmses.mean_ve(:,ii)));
        rmses.mean_clk_skew(:,ii)=zeros(size(rmses.mean_clk_skew(:,ii)));
        rmses.mean_clk_offset(:,ii)=zeros(size(rmses.mean_clk_offset(:,ii)));
       continue; 
    end
end
%plot rmses
ave_t=mean(delta_t);
ave_t1=mean(delta_t1);
a=rmses_plot(rmses);

% b = plot_rmses(result, trajectories);
% a = iterplot(param,state,trajectories);
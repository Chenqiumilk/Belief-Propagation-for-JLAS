function topology = obtain_topology(param, trajectories)
M=param.n_of_node;
N=param.time_steps;
topology.no_to_no = zeros(8,8,101);
topology.no_to_an = zeros(8,4,101);
for n=1:(N+1)
    for m=1:M
        dist_to_node = sqrt((trajectories(1,m,n)-trajectories(1,:,n)).^2+(trajectories(2,m,n)-trajectories(2,:,n)).^2);
        indx = find(dist_to_node<60 & dist_to_node>0);
        topology.no_to_no(m,indx,n) = ones(size(topology.no_to_no(m,indx,n)));
        topology.no_to_no(indx,m,n) = ones(size(topology.no_to_no(indx,m,n)));
        dist_to_anchor = sqrt((trajectories(1,m,n)-param.anchor(:,1)).^2+(trajectories(2,m,n)-param.anchor(:,2)).^2);
        indx_1 = find(dist_to_anchor<60 & dist_to_anchor>0);
        topology.no_to_an(m,indx_1,n) = ones(size(topology.no_to_an(m,indx_1,n)));
    end
end

end 
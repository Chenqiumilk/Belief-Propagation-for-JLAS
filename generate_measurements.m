function measurements = generate_measurements(param, trajectories, topology)
M=param.n_of_node;
N=param.time_steps;
edge1 = topology.no_to_no;
edge2 = topology.no_to_an;
measurements.no_to_an = zeros(M,4,N);
measurements.no_to_no = zeros(M,M,N);
time_true=0:0.2:20;
c=param.speed_light;
trajectories_clk = zeros (M,N);
true_time = 0:0.2:20;
for i = 1:(N+1)
    trajectories_clk(:,i) =( true_time(i)*trajectories(5,:,i)+trajectories(6,:,i))';
end

for n=1:N
    for m=1:M
        for i=1:4
            if(edge2(m,i,n))
                dist=sqrt((trajectories(1,m,n)-param.anchor(i,1))^2+(trajectories(2,m,n)-param.anchor(i,2))^2);
                measurements.no_to_an(m,i,n) = trajectories(5,m,n)*(time_true(n)+ dist/c)+trajectories(6,m,n)+randn*param.measurement_noise;
            end
            
        end
        for i=1:M
            if(edge1(m,i,n))
                dist = sqrt((trajectories(1,m,n)-trajectories(1,i,n))^2+(trajectories(2,m,n)-trajectories(2,i,n))^2);
                t_send = (trajectories_clk(i,n)-trajectories(6,i,n))/trajectories(5,i,n);
                measurements.no_to_no(m,i,n) = trajectories(5,m,n)*(t_send + dist/c) + trajectories(6,m,n)+randn*param.measurement_noise;
            end
        end
    end
    
end



end
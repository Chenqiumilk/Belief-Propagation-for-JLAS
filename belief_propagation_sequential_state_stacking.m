function result = belief_propagation_sequential_state_stacking(param, trajectories, topology, measurements,initialisation)
M=param.n_of_node;
N=param.time_steps;

T = param.T;
n_of_iter = param.n_of_iter;
trans_1=[1,0,T,0;0,1,0,T;0,0,1,0;0,0,0,1];
trans_2=[1,0;0,1];

trans = blkdiag(trans_1,trans_2);
%shape_1=[0.5*T*T,0;0,0.5*T*T;T,0;0,T];
%shape_2=eye(2);
%shape = blkdiag(shape_1,shape_2);
driving_noise=param.driving_noise;
measurement_noise = param.measurement_noise;
alpha = param.alpha;
beta = param.beta;
time_true=0:0.2:20;
Q1=[driving_noise(1)/3*(T^3),0,driving_noise(1)/2*(T^2),0;0,driving_noise(1)/3*(T^3),0,driving_noise(1)/2*(T^2);driving_noise(1)/2*(T^2),0,driving_noise(1)*T,0;0,driving_noise(1)/2*(T^2),0,driving_noise(1)*T];
% Q2=[T,1/2*(T^2);1/2*(T^2),1/3*(T^3)]*driving_noise(2);
Q2=[1,0;0,1]*driving_noise(2);

%clock trajectory
clk_traj = zeros(M,N+1);

for n =1:(N+1)
    clk_traj(:,n)=(trajectories(5,:,n)*time_true(n)+trajectories(6,:,n))';
end
c=param.speed_light;
mean_ini = initialisation.mean;
cov_ini = initialisation.cov;

edge1 = topology.no_to_no;
edge2 = topology.no_to_an;

po_anc = param.anchor;

L = 6;

%% initialize the result vectors

C = zeros(L,L,M,N+1,2);
x_p = zeros(L, M);
C_p = zeros(L,L,M);

x = zeros(L,M,N+1,2);

time_stamp_no_to_an = measurements.no_to_an;
time_stamp_no_to_no = measurements.no_to_no;
measurements = cell(M,1);

for t=1:n_of_iter
    for m=1:M
        x(:,m,1,t) = mean_ini(:,m);
        C(:,:,m,1,t) = cov_ini(:,:,m);
    end
end

%% Iterate over all time steps
for n = 1:N
    %perform message passing iteration
    for t = 1:n_of_iter
        idx = -mod(n_of_iter,2)+2;
        idx1 = mod(t,2)+1;
        idx2 = -mod(t,2)+2;
        if(t==1)
            for m=1:M
                %one-step prediction
                x_p(:,m) = trans * x(:,m,n,idx);
                x(:,m,n+1,idx1) = x_p(:,m);
                C_p(:,:,m) = trans * C(:,:,m,n,idx) * trans' + blkdiag(Q1,Q2);
                C(:,:,m,n+1,idx1) = C_p(:,:,m);
                %obtain measurements
                z = zeros(sum(edge1(m,:,n))+sum(edge2(m,:,n)),1);
                k=0;
                for i=1:4
                    if(edge2(m,i,n))
                        k = k+1;
                        z(k) = time_stamp_no_to_an(m,i,n);
                    end
                end
                for i=1:M
                    if(edge1(m,i,n))
                        k = k+1;
                        z(k) = time_stamp_no_to_no(m,i,n);
                    end
                end
                measurements{m}=z;
                
            end
        end
        
        %(distributed) self update by measurements
        for m=1:M
            z=measurements{m};
            tao=length(z);
            mm=1;
            x_p_ini=x(:,m,n+1,idx1);
            C_p_ini=C(:,:,m,n+1,idx1);
            
            for j=1:4
                if(edge2(m,j,n))
                   L_s=L;
                   kappa = 3-L_s;
                   lambda = alpha^2*(L_s + kappa) -L_s;
                   X_s = zeros(L_s, 2*L_s+1);
                   x_s = zeros(L_s,1);
                   C_s = zeros(L_s);
                   x_s(1:L) = x_p_ini;
                   C_s(1:L,1:L) = C_p_ini;

                   X_s(:,1) = x_s;
                   X_s(:,2:L_s+1) = repmat(x_s,1,L_s) + sqrt(L_s + lambda) * sqrtm(C_s);
                   X_s(:, L_s + 2: 2*L_s+1) = repmat(x_s,1,L_s) - sqrt(L_s + lambda) * sqrtm(C_s);

                   Z = zeros(1,2*L_s+1);
                   for i=1:2*L_s+1
                       dist = sqrt((X_s(1,i)-po_anc(j,1))^2+(X_s(2,i)-po_anc(j,2))^2);
                       Z(i) = X_s(5,i)*(time_true(n)+dist/c)+X_s(6,i);%measurement model
                   end

                   z_p=lambda/(L_s + lambda)*Z(1)+sum(1/(2*(L_s + lambda))*Z(2:end));

                   P_zz = (lambda/(L_s + lambda) + 1 + alpha^2 + beta) * (Z(1)-z_p) * (Z(1) - z_p)'+ 1/(2 * (L_s +lambda)) *(Z(2:end) - z_p) * (Z(2:end) - z_p)';
                   P_zz = P_zz + measurement_noise^2;
                   P_xz = (lambda/(L_s + lambda) + 1 + alpha^2 + beta) * (X_s(:,1) - x_s) * (Z(1)-z_p)';
                   for i = 1:2*L_s
                       P_xz = P_xz + 1/(2*(L_s + lambda)) * (X_s(:,i+1)-x_s) * (Z(i+1)-z_p)'; 
                   end
                   K = P_xz/P_zz;
                   x_test_pd = x_p_ini + K * (z(mm) - z_p);
                   C_test_pd = C_p_ini - K*P_zz*K';
                   %[~,d]=decom(C_test_pd);
                   d=eig(C_test_pd);
                  % if any(diag(d) < 0)
                   if any(d<0)
                      
                      mm=mm+1;
                      continue;

                   end
%                    if any(diag(d(5:6,5:6))<0)
%                        
%                    end
                   x_p_ini=x_test_pd;
                       
                   C_p_ini=C_test_pd;
                   mm=mm+1;
                   
                end    
            end
            
            for j=1:M
                if(edge1(m,j,n))
                    L_s = 10;
                    kappa = 3-L_s;
                    lambda = alpha^2*(L_s + kappa) -L_s;
                    
                    X_s = zeros(L_s, 2*L_s+1);
                    x_s = zeros(L_s,1);
                    C_s = zeros(L_s);
                    
                    x_s(1:L) = x_p_ini;
                    C_s(1:L,1:L) = C_p_ini;
                    x_s(7 : 10) = [x(1:2,j,n+1,idx1);x(5:6,j,n+1,idx1)];
                    C_s(7 : 10, 7 : 10) = blkdiag(C(1:2,1:2,j,n+1,idx1),C(5:6,5:6,j,n+1,idx1));
                    X_s(:,1) = x_s;
                    X_s(:,2:L_s+1) = repmat(x_s,1,L_s) + sqrt(L_s + lambda) * sqrtm(C_s);
                    X_s(:, L_s + 2: 2*L_s+1) = repmat(x_s,1,L_s) - sqrt(L_s + lambda) * sqrtm(C_s);
                    
                    Z = zeros(1,2*L_s+1);
                    for i = 1:2*L_s+1
                        dist = sqrt((X_s(1,i)-X_s(7,i))^2+(X_s(2,i)-X_s(8,i))^2);
                        t_send = (clk_traj(j,n)-X_s(10,i))/X_s(9,i);
                        Z(i) = X_s(5,i)*(t_send + dist/c) + X_s(6,i);
                    
                    end
                    z_p = lambda/(L_s + lambda)*Z(1)+sum(1/(2*(L_s + lambda))*Z(2:end));
                    P_zz = (lambda/(L_s + lambda) + 1 + alpha^2 + beta) * (Z(1)-z_p) * (Z(1) - z_p)'+ 1/(2 * (L_s +lambda)) *(Z(2:end) - z_p) * (Z(2:end) - z_p)';
                    P_zz = P_zz + measurement_noise^2;
                    P_xz = (lambda/(L_s + lambda) + 1 + alpha^2 + beta) * (X_s(:,1) - x_s) * (Z(1)-z_p)';
                    for i = 1:2*L_s
                        P_xz = P_xz + 1/(2*(L_s + lambda)) * (X_s(:,i+1)-x_s) * (Z(i+1)-z_p)'; 
                    end
                    
                    K = P_xz(1:6)/P_zz;
                    x_test_pd = x_p_ini + K * (z(mm) - z_p);
                    C_test_pd = C_p_ini - K*P_zz*K';
                    %[~,d]=decom(C_test_pd);
                   % if any(diag(d) < 0)
                    d=eig(C_test_pd);
                    if any(d<0)  
                      mm=mm+1;
                      continue;

                    end
                    x_p_ini=x_test_pd;
                       
                    C_p_ini=C_test_pd;
                    mm=mm+1;
                    
                    
                end
            end
            x(:,m,n+1,idx2)= x_p_ini;
%             x_p_ini
            C(:,:,m,n+1,idx2)= C_p_ini;
%             C_p_ini
        end
        
        
        
    end
end

result.x = x(:,:,:,idx2);
result.rmse = zeros(N+1,M);
for m=1:M
    tmp = x(:,m,:,idx2);
    for i=1:N+1
        result.rmse(i,m) = norm(trajectories(:,m,i)-tmp(:,i));
    end
end

 



end
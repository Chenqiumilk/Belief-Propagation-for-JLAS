function [J,crlb_i]=crlb_cal1(trajectories, param, topology)

crlb_i=zeros(4,4,param.time_steps+1);
traj=squeeze(trajectories(1:4,1,:));
R=1;
edge1=topology.no_to_no;
edge2=topology.no_to_an;
T=param.T;
trans_1=[1,0,T,0;0,1,0,T;0,0,1,0;0,0,0,1];
% trans_2=[1,0;T,1];
% phi=blkdiag(trans_1,trans_2);
phi=trans_1;
driving_noise=param.driving_noise;
Q1=[driving_noise(1)/3*(T^3),0,driving_noise(1)/2*(T^2),0;0,driving_noise(1)/3*(T^3),0,driving_noise(1)/2*(T^2);driving_noise(1)/2*(T^2),0,driving_noise(1)*T,0;0,driving_noise(1)/2*(T^2),0,driving_noise(1)*T];
% Q2=[T,1/2*(T^2);1/2*(T^2),1/3*(T^3)]*driving_noise(2);
% Q= blkdiag(Q1,Q2);
Q=Q1;
D11=phi'/Q*(phi);
D12=-phi'/Q;
D21=D12';
C0=[[10 0 0 0 ];[0 10 0 0 ];
        [0 0 1 0 ];[0 0 0 1 ]];
J0 = eye(4)/C0;

J=zeros(4,4,param.time_steps+1);
J(:,:,1)=J0;
crlb_i(:,:,1)=C0;
theta_0=[traj(1,1) + randn * sqrt(C0(1,1));traj(2,1) + randn * sqrt(C0(2,2)); traj(3,1) + randn * sqrt(C0(3,3));traj(4,1) + randn * sqrt(C0(4,4))];
traj(:,1)=theta_0;
anchor=param.anchor;
t_send=0;
M=param.n_of_node;
required=zeros(4,4,param.time_steps);
required1=zeros(2,2,param.time_steps);
required2=zeros(4,4,param.time_steps);
% c=param.speed_light;
for n=1:param.time_steps
    no_mea=sum(edge1(1,:,n))+sum(edge2(1,:,n));
    H=zeros(no_mea,4);
    %for each cooperative node, calculate the row vector H_ij
    %1) obtain the states of a neighboring node j, using the topology
    k=0;
    for i=1:4
        %but the states you get from the neighboring nodes are not true
        %value. if they are anchors, they are true value. If they are also
        %need localization and synchronization, the states are with
        %uncertainty.
        %if threat the pair states as an augmented one?   H will be
        %no_mea*(6+4)
        %use traj first...to see if there is a reasonable result
        if(edge2(1,i,n))
            k=k+1;
            temp_d=sqrt((traj(1,n+1)-anchor(i,1))^2+(traj(2,n+1)-anchor(i,2))^2);
            H(k,:)=[(traj(1,n+1)-anchor(i,1))/temp_d, (traj(2,n+1)-anchor(i,2))/temp_d, 0,0];
            
        end
        
    end
    for i=1:M
        if(edge1(1,i,n))
            k=k+1;
            temp_d=sqrt((traj(1,n+1)-trajectories(1,i,n+1))^2+(traj(2,n+1)-trajectories(2,i,n+1))^2);
            H(k,:)=[(traj(1,n+1)-trajectories(1,i,n+1))/temp_d, (traj(2,n+1)-trajectories(2,i,n+1))/temp_d,0,0];
            
        end
    end
%     t_send=t_send+0.2;
    %2) calculate Hij using the trajectories, the first one is the priori
    %information.
    
    %form the D22
    D22=eye(4)/Q+H'/R*H;
    %Calculate J_n
    J(:,:,n+1)=D22-D21/(J(:,:,n)+D11)*D12;
    required(:,:,n)=D21/(J(:,:,n)+D11)*D12;
    required1(:,:,n)=H(:,1:2)'/R*H(:,1:2);
    required2(:,:,n)=eye(4)/Q;
    crlb_i(:,:,n+1)=eye(4)/J(:,:,n+1);
end
figure
plot(squeeze(crlb_i(1,1,:)))
% figure
% plot(squeeze(crlb_i(3,3,:)))
figure
plot(squeeze(required(1,1,:)))
figure
plot(squeeze(required2(1,1,:)))
figure
plot(squeeze(1/required1(1,1,:)))

end
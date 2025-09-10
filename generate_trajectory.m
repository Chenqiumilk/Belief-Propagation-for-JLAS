function trajectories = generate_trajectory(param)

x=param.node_ini;
M=length(x(:,1));
N=param.time_steps;
trajectories=zeros(6,M,N+1);
w=zeros(M,2);
w(:,1)=1+1.5*(1e-5)*randn(M,1);
w(:,2)=1e-2*randn(M,1);
desti=param.destinations;
v=zeros(M,2);
T=param.T;
v=(desti-x)./(N*T);
trajectories(:,:,1)=[x,v,w]';


trans_1=[1,0,T,0;0,1,0,T;0,0,1,0;0,0,0,1];
trans_2=[1,0;0,1];
shape=[0.5*T*T,0;0,0.5*T*T;T,0;0,T];
driving_noise=param.driving_noise;
Q1=[driving_noise(1)/3*(T^3),0,driving_noise(1)/2*(T^2),0;0,driving_noise(1)/3*(T^3),0,driving_noise(1)/2*(T^2);driving_noise(1)/2*(T^2),0,driving_noise(1)*T,0;0,driving_noise(1)/2*(T^2),0,driving_noise(1)*T];
% Q2=[T,1/2*(T^2);1/2*(T^2),1/3*(T^3)]*driving_noise(2);
Q2=[1,0;0,1]*driving_noise(2);
%position trajectories
for m=1:M
    for n=1:N
        trajectories(1:4,m,n+1)=trans_1*trajectories(1:4,m,n)+randn(4,1).*diag(Q1);   
    end
end

%clock trajectories
for m=1:M
    for n=1:N
        trajectories(5:6,m,n+1)=trans_2*trajectories(5:6,m,n)+ randn(2,1).*diag(Q2);
       % trajectories(5:6,m,n+1)=trans_2*trajectories(5:6,m,n)+[T*randn*driving_noise(2);0.5*T*T*randn*driving_noise(2)];
    end
end


trajectories_clk = zeros (M,N);
true_time = 0:0.2:20;
for i = 1:(N+1)
    trajectories_clk(:,i) =( true_time(i)*trajectories(5,:,i)+trajectories(6,:,i))';
end
figure
plot(true_time,'-*');
hold on
for i =1 :2
    plot(trajectories_clk(i,:));
end

% figure
% edge2=zeros(M,4);
% edge1=zeros(M,M);
% for m=1:M
%     dist_to_node = sqrt((trajectories(1,m,60)-trajectories(1,:,60)).^2+(trajectories(2,m,60)-trajectories(2,:,60)).^2);
%     indx = find(dist_to_node<50 & dist_to_node>0);
%     edge1(m,indx) = ones(size(edge1(m,indx)));
%     edge1(indx,m) = ones(size(edge1(indx,m)));
%     dist_to_anchor = sqrt((trajectories(1,m,60)-param.anchor(:,1)).^2+(trajectories(2,m,60)-param.anchor(:,2)).^2);
%     indx_1 = find(dist_to_anchor<50 & dist_to_anchor>0);
%     edge2(m,indx_1) = ones(size(edge2(m,indx_1)));
% end
% for i=1:M
%     for j=1:M
%         if edge1(i,j)
%             line([trajectories(1,i,60) trajectories(1,j,60)],[trajectories(2,i,60) trajectories(2,j,60)],'Color',[0.80,0.80,0.80],'LineStyle','--');
%             hold on
%             grid on
%         end
%     end
%     for k=1:4
%         if edge2(i,k)
%             p3=line([trajectories(1,i,60) param.anchor(k,1)],[trajectories(2,i,60) param.anchor(k,2)],'Color',[0.80,0.80,0.80],'LineStyle','--');
%         end
%     end
% end
% for m=1:M
%     p2=plot(squeeze(trajectories(1,m,1:60)),squeeze(trajectories(2,m,1:60)),'Color','black','LineWidth',1);
%     
% end
% scatter(param.anchor(:,1),param.anchor(:,2),'*','MarkerEdgeColor',[.00,.45,.74],'LineWidth',2);
% 
% p1=scatter(param.node_ini(:,1),param.node_ini(:,2),'o','filled', 'MarkerEdgeColor',[.85,.33,.10],'MarkerFaceColor',[.85,.33,.10],'LineWidth',0.5);
% % scatter(squeeze(trajectories(1,:,end)),squeeze(trajectories(2,:,end)),'filled','d','MarkerEdgeColor',[0,0,0],'MarkerFaceColor',[0,0,0]);
% for m=1:M
% %     arrowPlot(squeeze(trajectories(1,m,55:70)),squeeze(trajectories(2,m,55:70)),'number',1,'color',[0,0,0],'scale',1.5);
%     arrow([trajectories(1,m,55) trajectories(2,m,55)],[trajectories(1,m,60) trajectories(2,m,60)],10);
% end
% legend([p1,p2,p3],'Initial position','Trajectory','Connection at half trajectory','Location','northeast');
% xlabel('x(m)');
% ylabel('y(m)');

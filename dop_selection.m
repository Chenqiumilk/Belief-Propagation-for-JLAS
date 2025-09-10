%用两个带有不同观测误差的观测值求一下dop
%先求H
%先设定三组不同的两个吧，给一个目标agent
close all
ag=[60,60,0.2,0.2,0.98,1]';
nei=[10,100,0.96,-1;
    20,10,0.99,1.2;
    50,70,0.98,-0.6;
    60,50,0.96,1.3;
    80,32,0.99,0.8;
    90,88,0.91,-0.89];
nei_C=[25,25,2,6;20,20,1.8,5;15,15,1.6,4;10,10,1.4,3;5,5,1.2,2;1,1,1,1]; %6*4 diag elements
figure
scatter(nei(:,1),nei(:,2),'*');
hold on
grid on
scatter(ag(1),ag(2));

C_0=diag([10,10,2,2,1,1]);
x_0=ag+randn(6,1).*sqrt(diag(C_0));

%generate measurements
%R=[300,250,200,15,10,0.5]*10^(-9);
R=ones(1,6)*10^(-8);
%R=ones(1,6);
mea=zeros(6,1);
mea1=zeros(6,1);
speed_light=3*10^8;
t_true=0;
for i=1:6
    dis=sqrt((ag(1)-nei(i,1))^2+(ag(2)-nei(i,2))^2);
    mea(i)=ag(5)*(t_true+dis/speed_light)+ag(6)+randn*R(i);
    mea1(i)=dis+randn*1;
end
%calculate H matrix for arbitrary groups of 3
m_group=[1,2,3;2,3,4;3,4,5;4,5,6;1,5,6;2,5,6;3,5,6;1,4,6;2,4,6;3,4,6];
[m,~]=size(m_group);
H1=zeros(3,2,m);
H2=zeros(3,2,m);
dop=zeros(m,1);
for i=1:m
    for j=1:3
        dist_=sqrt((x_0(1)-nei(m_group(i,j),1))^2+(x_0(2)-nei(m_group(i,j),2))^2);
  
        h1=(x_0(1)-nei(m_group(i,j),1))/dist_;
        h2=(x_0(2)-nei(m_group(i,j),2))/dist_;
       % h1=x_0(5)*(x_0(1)-nei(m_group(i,j),1))/(speed_light*dist_);
        %h2=x_0(5)*(x_0(2)-nei(m_group(i,j),2))/(speed_light*dist_);
        h5=dist_/speed_light+t_true;
        h6=1;
        H1(j,:,i)=[h1,h2];
        H2(j,:,i)=[h5,h6];
    end
    R(m_group(i,:))
    term=H1(:,:,i)'*H1(:,:,i);
    term1=H2(:,:,i)'*H2(:,:,i);
    [U,S,V]=svd(term);
    [U1,S1,V1]=svd(term1);
    aa=sqrt(trace(V/S*U'))/(1e8)
    bb=sqrt(trace(V1/S1*U1'))/(1e7)
    %term=inv(sym(H(:,:,i)'/diag(R(m_group(i,:)))*H(:,:,i)));
    %term=inv(H(:,:,i)'*H(:,:,i));
    dop(i)= 0.5*aa+0.5*bb;
    %dop(i)=sqrt(trace(term));
end
min_m=find(dop==min(dop));

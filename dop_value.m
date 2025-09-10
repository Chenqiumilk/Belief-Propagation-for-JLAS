%anchor positions
s=[100,0;0,100;200,100;100,200];
figure
scatter(s(:,1),s(:,2));
%true position of the target
x_tr=[100,100;400,-100];
n_tar=2;
%distance measurements
v_m=2;%metres
R=diag([4,4,4,4]);
mea=zeros(n_tar,4);
for n=1:n_tar
    for j=1:4
        mea(n,j)=sqrt((s(j,1)-x_tr(n,1))^2+(s(j,2)-x_tr(n,2))^2)+randn*v_m;
    end
end
x_0=[10,10];
H=zeros(4,2);
r_est=zeros(4,1);
delta_r=zeros(4,1);
target=2;
ite=15;
DOP=zeros(ite,1);
dop=zeros(4,1);
for i=1:ite
    for j=1:4
        r_est(j)=sqrt((x_0(1)-s(j,1))^2+(x_0(2)-s(j,2))^2);
        delta_r(j)=mea(target,j)-r_est(j);
        H(j,:)=[(x_0(1)-s(j,1))/r_est(j), (x_0(2)-s(j,2))/r_est(j)];
        dop(j)=sqrt(trace((H(j,:)'*R(j,j)^(-1)*H(j,:))^(-1)));
    end
    delta_x=(H'*R^(-1)*H)^(-1)*(H')*R^(-1)*delta_r;
    x_0=x_0+delta_x';
    DOP(i)=sqrt(trace((H'*R^(-1)*H)^(-1)));
end
figure 
plot(DOP);
rmse=sqrt((x_0(1)-x_tr(target,1))^2+(x_0(2)-x_tr(target,2))^2)
%geometry 确实影响rmse和dop值

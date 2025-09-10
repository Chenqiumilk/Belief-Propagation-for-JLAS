function a=plot_fig3(param)
figure

M=param.n_of_node;
edge2=zeros(M,4);
edge1=zeros(M,M);
for m=1:M
    dist_to_node = sqrt((param.node_ini(m,1)-param.node_ini(:,1)).^2+(param.node_ini(m,2)-param.node_ini(:,2)).^2);
    indx = find(dist_to_node<50 & dist_to_node>0);
    edge1(m,indx) = ones(size(edge1(m,indx)));
    edge1(indx,m) = ones(size(edge1(indx,m)));
    dist_to_anchor = sqrt((param.node_ini(m,1)-param.anchor(:,1)).^2+(param.node_ini(m,2)-param.anchor(:,2)).^2);
    indx_1 = find(dist_to_anchor<50 & dist_to_anchor>0);
    edge2(m,indx_1) = ones(size(edge2(m,indx_1)));
end
for i=1:M
    for j=1:M
        if edge1(i,j)
            p3=line([param.node_ini(i,1) param.node_ini(j,1)],[param.node_ini(i,2) param.node_ini(j,2)],'Color',[0.80,0.80,0.80],'LineStyle','--');
            hold on
            grid on
        end
    end
    for k=1:4
        if edge2(i,k)
            line([param.node_ini(i,1) param.anchor(k,1)],[param.node_ini(i,2) param.anchor(k,2)],'Color',[0.80,0.80,0.80],'LineStyle','--');
        end
    end
end
p1=scatter(param.anchor(:,1),param.anchor(:,2),'o','filled','LineWidth',2);

p2=scatter(param.node_ini(:,1),param.node_ini(:,2),'*','LineWidth',2);
legend([p1,p2,p3],'Anchor','Device','Connection')
a=1;
xlabel('x(m)');
ylabel('y(m)');

end
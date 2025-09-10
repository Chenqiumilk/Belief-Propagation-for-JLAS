function rmses=iterplot(param,state,trajectories)
rmses.mean_po=zeros(101,param.tt);
rmses.mean_ve=zeros(101,param.tt);
rmses.mean_clk_skew=zeros(101,param.tt);
rmses.mean_clk_offset=zeros(101,param.tt);
for ii=1:param.tt
    m=state(:,:,:,ii);
    
    
    rmses.position=zeros(101,8);
    rmses.velocity=zeros(101,8);
    rmses.clk_skew = zeros(101,8);
    rmses.clk_offset = zeros(101,8);
    for i=1:8
        rmses.position(:,i) = sqrt((m(1,i,:)-trajectories(1,i,:)).^2+(m(2,i,:)-trajectories(2,i,:)).^2);
        rmses.velocity(:,i) = squeeze(sqrt((m(3,i,:)-trajectories(3,i,:)).^2+(m(4,i,:)-trajectories(4,i,:)).^2));
        rmses.clk_skew(:,i) =abs(m(5,i,:)-trajectories(5,i,:));
        rmses.clk_offset(:,i) =abs(m(6,i,:)-trajectories(6,i,:));
    end
    rmses.mean_po(:,ii) = mean(rmses.position,2);
    rmses.mean_ve(:,ii) = mean(rmses.velocity,2);
    rmses.mean_clk_skew(:,ii) = mean(rmses.clk_skew,2);
    rmses.mean_clk_offset(:,ii) = mean(rmses.clk_offset,2);
end
rmses.m_po=mean(rmses.mean_po,2);
rmses.m_ve=mean(rmses.mean_ve,2);
rmses.m_clk_s=mean(rmses.mean_clk_skew,2);
rmses.m_clk_o=mean(rmses.mean_clk_offset,2);


figure
plot(rmses.m_po);
figure
plot(rmses.m_ve);
figure
plot(rmses.m_clk_s);
figure
plot(rmses.m_clk_o);
end
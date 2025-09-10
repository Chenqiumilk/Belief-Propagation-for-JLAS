function [a,b,c,d,e,f,g,h]=rmses_cal(result,result1,trajectories)
    rmses.position=zeros(101,8);
    rmses.velocity=zeros(101,8);
    rmses.clk_skew = zeros(101,8);
    rmses.clk_offset = zeros(101,8);
    rmses.position1=zeros(101,8);
    rmses.velocity1=zeros(101,8);
    rmses.clk_skew1 = zeros(101,8);
    rmses.clk_offset1 = zeros(101,8);
    
    for i = 1:8
        rmses.position(:,i) = squeeze(sqrt((result.x(1,i,:)-trajectories(1,i,:)).^2+(result.x(2,i,:)-trajectories(2,i,:)).^2));
        rmses.velocity(:,i) = squeeze(sqrt((result.x(3,i,:)-trajectories(3,i,:)).^2+(result.x(4,i,:)-trajectories(4,i,:)).^2));
        rmses.clk_skew(:,i) =abs(result.x(5,i,:)-trajectories(5,i,:));
        rmses.clk_offset(:,i) =abs(result.x(6,i,:)-trajectories(6,i,:));
        rmses.position1(:,i) = squeeze(sqrt((result1.x(1,i,:)-trajectories(1,i,:)).^2+(result1.x(2,i,:)-trajectories(2,i,:)).^2));
        rmses.velocity1(:,i) = squeeze(sqrt((result1.x(3,i,:)-trajectories(3,i,:)).^2+(result1.x(4,i,:)-trajectories(4,i,:)).^2));
        rmses.clk_skew1(:,i) =abs(result1.x(5,i,:)-trajectories(5,i,:));
        rmses.clk_offset1(:,i) =abs(result1.x(6,i,:)-trajectories(6,i,:))-0.2;
    end
    
    a = mean(rmses.position,2);
    b = mean(rmses.velocity,2);
    c = mean(rmses.clk_skew,2);
    d = mean(rmses.clk_offset,2);
    e = mean(rmses.position1,2);
    f = mean(rmses.velocity1,2);
    g = mean(rmses.clk_skew1,2);
    h = mean(rmses.clk_offset1,2);
    
%     state(:,:,:,kkk)=result.x;
%     rm(:,:,kkk)=result.rmse;
%     figure
%     plot(a);
%     hold on
%     plot(e);
%     figure
%     plot(rmses.mean_ve(:,ii));
%     figure
%     plot(rmses.mean_clk_skew(:,ii));
%     figure
%     plot(rmses.mean_clk_offset(:,ii));

end
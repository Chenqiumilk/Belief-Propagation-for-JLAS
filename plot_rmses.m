
function rmses = plot_rmses(result, trajectories)
rmses.position=zeros(101,8);
rmses.velocity=zeros(101,8);
rmses.clk_skew = zeros(101,8);
rmses.clk_offset = zeros(101,8);
for i = 1:8
    rmses.position(:,i) = squeeze(sqrt((result.x(1,i,:)-trajectories(1,i,:)).^2+(result.x(2,i,:)-trajectories(2,i,:)).^2));
    rmses.velocity(:,i) = squeeze(sqrt((result.x(3,i,:)-trajectories(3,i,:)).^2+(result.x(4,i,:)-trajectories(4,i,:)).^2));
    rmses.clk_skew(:,i) =abs(result.x(5,i,:)-trajectories(5,i,:));
    rmses.clk_offset(:,i) =abs(result.x(6,i,:)-trajectories(6,i,:));
end

rmses.mean_po = mean(rmses.position,2);
rmses.mean_ve = mean(rmses.velocity,2);
rmses.mean_clk_skew = mean(rmses.clk_skew,2);
rmses.mean_clk_offset = mean(rmses.clk_offset,2);

figure
plot(rmses.mean_po);
figure
plot(rmses.mean_ve);
figure
semilogy(rmses.mean_clk_skew);
figure
plot(rmses.mean_clk_offset);

end

function rmses=rmses_plot(rmses)
rmses.mean_po(:,all(rmses.mean_po==0,1))=[];
rmses.mean_ve(:,all(rmses.mean_ve==0,1))=[];
rmses.mean_clk_skew(:,all(rmses.mean_clk_skew==0,1))=[];
rmses.mean_clk_offset(:,all(rmses.mean_clk_offset==0,1))=[];
rmses.m_po=mean(abs(rmses.mean_po),2);
rmses.m_ve=mean(abs(rmses.mean_ve),2);
rmses.m_clk_s=mean(rmses.mean_clk_skew,2);
rmses.m_clk_o=mean(abs(rmses.mean_clk_offset),2);

rmses.mean_po1(:,all(rmses.mean_po1==0,1))=[];
rmses.mean_ve1(:,all(rmses.mean_ve1==0,1))=[];
rmses.mean_clk_skew1(:,all(rmses.mean_clk_skew1==0,1))=[];
rmses.mean_clk_offset1(:,all(rmses.mean_clk_offset1==0,1))=[];
rmses.m_po1=mean(abs(rmses.mean_po1),2);
rmses.m_ve1=mean(abs(rmses.mean_ve1),2);
rmses.m_clk_s1=mean(rmses.mean_clk_skew1,2);
rmses.m_clk_o1=mean(abs(rmses.mean_clk_offset1),2);
figure
plot(rmses.m_po);

% plot(rmses.m_po1);
figure
plot(rmses.m_ve);

% plot(rmses.m_ve1);

figure
semilogy(rmses.m_clk_s);

% plot(rmses.m_clk_s1);
figure
semilogy(abs(rmses.m_clk_o));

% plot(rmses.m_clk_o1);
end
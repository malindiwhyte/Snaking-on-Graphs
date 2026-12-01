%This is the driver which will compute and plot the average number of runs over a
%range of values of p 

num_p= 9;
p=linspace(.1,.9,num_p);
n=1000; %num runs
N= 100; %size of graphs
mean_branches = zeros(1, num_p);
std_branches = zeros(1, num_p);
num_ties = zeros(1, num_p);
num_isola = zeros(1, num_p);
for i=1:num_p
    [mean_branches(i) , std_branches(i), num_ties(i), num_isola(i)] = isola_formation_fixed_p(p(i),n,N,0);
end
% Plot the results

figure(1); clf;
tiledlayout(1,3,'TileSpacing','Compact','Padding','Compact');

nexttile;
errorbar(p, mean_branches, std_branches);
xlabel('Probability of Edge p');
ylabel('Average Number of Branches');

nexttile; 
plot(p,num_ties)
xlabel('Probability of Edge p');
ylabel('Number of Ties');

nexttile;
plot(p,num_isola)
xlabel('Probability of Edge p');
ylabel('Number of Isolas');
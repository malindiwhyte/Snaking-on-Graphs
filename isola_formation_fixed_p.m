function[mean_branches , std_branches, num_ties, num_isolas] = isola_formation_fixed_p(p,n, N,plotting)
%This function has the same capabilities as fixed_p. It aslo specifically
%calcuales the proportion of runs resulting in a pesudo-isolas formed as a
%function of the degree of the initial SDN 
%INPUT
% plot: 0 or 1 for plotting histogram of # of branches
% n: number of graphs G(N,p)
% N: number of nodes
% p: probability of edge creation
%OUTPUT
% meanBranches: the average number of branches up (restricted to no ties)
% stdBranches: the standard deviation of # of branches up (restricted to no
% ties)
% num_ties: number runs terminated because of tie on excitation condition
% num_isola: number of runs that resulted in a pseudo-isola (restricted to
% no ties)

% Set random seed
rng(10);

branches = zeros(N*n,1);
ties 	 = zeros(2,N*n);
deg_s_isola = zeros(3,N); % i=deg_snd, [#isolas,#runs,#branches>2]
A=zeros(N,N);

for j=1:n
    while true
        A = triu(rand(N) < p, 1);
        A = A + A';
        % connectivity check
        if max(conncomp(graph(A))) == 1
            break;
        end
    end
    for i=1:N %iterate through all nodes as SDN
        s = i;
        deg_s= sum(A(s,:));
        [num_branches,is_tie] = get_branches(A,s);
        if sum(is_tie) == 0 || num_branches > 2
            deg_s_isola(2,deg_s) = deg_s_isola(2,deg_s)+1;
            if num_branches == 2
                deg_s_isola(1,deg_s) = deg_s_isola(1,deg_s)+1;
            end
            if num_branches > 2
                deg_s_isola(3,deg_s) = deg_s_isola(3,deg_s)+1;
            end
        end
        branches((j-1)*N+i) = num_branches;
        ties(:,(j-1)*N+i)   = is_tie;
    end
end

%Calculate statistics: no ties
mean_branches = mean(branches(sum(ties) == 0));
std_branches = std(branches(sum(ties) == 0));

% Count the total number of ties
t = sum(ties); 
t(t>0)=1;
num_ties = sum(t);

%Calculate the proportion of isolas 
num_isolas= sum(branches(sum(ties) == 0)==2)/(N*n-num_ties);

if plotting==1
    %Make histogram
	branches = branches - 1;
    x_min = min(branches(sum(ties) == 0));
    x_max = max(branches(sum(ties) == 0));
    edges = (x_min-0.5):(x_max+0.5); % edges centered on integers

%{
	figure(1); clf;
    tiledlayout(1,4,'TileSpacing','Compact','Padding','Compact');

    nexttile;
    histogram(branches(sum(ties) == 0),edges,'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k')
    title('No ties');
    xticks(x_min:x_max)
    xlabel('Number of branches');
    ylabel('Number of Runs')

    nexttile;
    histogram(branches(ties(1,:) == 1),edges,'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k')
    title('mu=0 ties');
    xticks(x_min:x_max)
    xlabel('Number of branches');

    nexttile;
    histogram(branches(ties(2,:) == 1),edges,'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k')
    title('mu=1 ties');
    xticks(x_min:x_max)
    xlabel('Number of branches');
%}

	%Calculate expexted transition
	deg_trans = N*p - sqrt(N*p)*(1-p)*(sqrt(2*log(N)) - (log(log(N))+log(4*pi))/(2*sqrt(2*log(N))));

	%Calculate degree distribution
	deg_dist = binopdf(1:N-1, N - 1, p);
	deg_dist(N) = 0;
	deg_dist = deg_dist/max(deg_dist);

	figure(2); clf(2);
    t = tiledlayout(2,1,'TileSpacing','Compact','Padding','Compact');
	title(t, "p="+p, 'FontSize', 30);

	set(2,'DefaultAxesFontSize', 24)
	r = 200;
	l = 4;

    nexttile; hold on;
	idx = find(deg_s_isola(2, :) ~= 0);
	line([N*p N*p], [0 1], 'Color', 'red', 'LineWidth', l, 'LineStyle',':');
	line([deg_trans deg_trans], [0 1], 'Color', 'blue', 'LineWidth', l, 'LineStyle',':');
	scatter(idx, deg_dist(idx), r, 'r', 'filled');
	scatter(idx, deg_s_isola(1,idx)./deg_s_isola(2,idx), r, 'b', 'filled');
	ylim([0 1.001]);
	box on;
	
    nexttile; hold on;
    h = histogram(branches(sum(ties) == 0),edges,'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k');
    yscale('log');
    xticks(x_min:x_max)
	xtickangle(0);
	box on;

    %extract counts and save as mat file
	branch_counts = h.Values;
    edges = h.BinEdges ;
    branch_num = edges(1:end-1) + .5;
    save(sprintf('num_branches_%.2f.mat',p), 'branch_counts', 'branch_num');

   	set(findobj(t, 'Type', 'line'), 'LineWidth', l);
   	set(findobj(t, 'Type', 'axes'), 'LineWidth', 1.5);
   
end
end
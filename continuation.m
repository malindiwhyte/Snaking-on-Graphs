function [num_branches] = continuation(A,sdn,plotting)
%This function is used as a sanity check. It finds the entire branch of equilibria
% through continuation so can compare the number of branches found. 
% called by: test_func
% Inputs: 
%  A: adjacency matrix 
%  sdn: initial excited node
%  plotting: 0 or 1 for plotting bifurcation diagram 
% Outputs:
% num_branches: the number of nodes that are excited (to stable branch) not including the SDN; 0 = isola




% Test
% A=zeros(50,50);
% while any(sum(A)==0)
%     A = triu(rand(50) < .9, 1); %adjacancy mmatrix
%     A = A + A';
% end
% A=zeros(12,12); %adjacency matrix
%
%     %path graph
%     A(1,2)=1;
%     A(2,3)=1;
%     A(2,5)=1;
%     A(3,4)=1;
%     A(3,10:11)= ones(1,2);
%     A(5,6:9) = ones(1,4);
%     A(10:11,12) =ones(2,1);
%
% A= A + A';
%%
n = width(A);
L=sparse(A-diag(sum(A)));
% Parameters
p(1) = 0.01; %coupling param
p(2) = 0.2; %bifurcation param

% Initial conditions
up = sqrt(1 + sqrt(1 - p(2)));
um = sqrt(1 - sqrt(1 - p(2)));
m  = sdn;
u    = zeros(n, 1);
u(m) = um; %excited node put on middle branch

% SH function handle
model = @(u, p) RHS(u, p, L);
% Solve for first solution
opts = optimset('Display', 'off', 'Jacobian', 'on');
u0 = fsolve( @(u) model(u, p), u, opts);

% Continuation
%nsteps 	 =35000;
nsteps = 10000;
icp 	 = 2; % parameter to continue in
%stepsize = 0.00025;
stepsize = .001;
[bd, sol] = TangentContinuation(model, u0, p, icp, stepsize, nsteps, 0);
%[bd, sol] = SecantContinuation(model, u0, p, icp, stepsize, nsteps);

%Calculate number of branches
%indices where param crosses .5
param_cross = find(diff(sign(bd(:,2)-.5*ones(size(bd(:,2))))) ~= 0); % indices where parameter crosses 0.5
sol_norm = bd(param_cross,3); %#ok<FNDSB> %norm of solution at iteration steps that cross .5

idx = find(diff(sol_norm) <= 0, 1);  % first non-increasing step. Gives the number of upward crosses through 0.5
%num_branches = length(find(diff(sol_norm)>0))/2; %Check if solution norm increased (upward branch)
if isempty(idx)
    disp('Did not calculate all upwards branches: Increase number of steps')
    num_branches = 0;
else
    num_branches = (idx-3)/2;%this is equal to the number of nodes that are excite (to stable branch) not including the SDN. 0 = isola.
end



% ol_change = sign(sol(param_cross + ones(size(param_cross)))- sol(param_cross));
% param_change = find(diff(sign(diff(bd(:,2)))) ~= 0); %indices where param direction changes sign
% sol_change = sign(sol(param_change + ones(size(param_change)))- sol(param_change)); %if the solution increases or decreases
% %get only upward branches
%num_branches = length(param_cross(sol_change > 0));

%plot bifurcation diagram
if plotting == 1
    figure(1); clf;
    tiledlayout(1,3,'TileSpacing','Compact','Padding','Compact');

    nexttile;
    title('Bifurcation diagram');
    plot(bd(4:nsteps,2),  bd(4:nsteps,3).^2, '-');
    xlabel('mu'); ylabel('norm u');

    CM = brewermap([],'RdBu');
    nexttile;
    U = sol(:, :);
    image(U, 'CDataMapping', 'scaled');
    ax = gca; ax.YDir = 'normal';
    clim([0 up])
    colormap(CM)
    colorbar()


    nexttile;
    G = graph(A);
    plot(G, 'Layout', 'force', 'NodeColor', 'b', 'MarkerSize', 8, ...
        'LineWidth', 1.5, 'EdgeColor', 'k');
end
end

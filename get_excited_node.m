function [new_SDN,is_tie, branch_up] = get_excited_node(A,s)
%This function finds the next node that will be recruited to the unstable
%branch at mu=0 and if it will go to the stable or trivial branch at mu=1
%called by: get_branches
% Inputs: 
%  A: adjacency matrix 
%  s binary vector (Nx1), s_i=1 i is SDN 0 o.w.
%  mu: 0 or 1 (left or right side of brnach)

% Outputs:
%   new_SDN: node that will excited at mu=0 
%   is_tie: binary 2 x 1 vector. first entry 1 if tie for mu=0 
%   second entry 1 if tie for mu= 1 
%   branch_up: 1 if branch snakes up 0 if goes down 

is_tie = zeros(2,1); 
branch_up = 1;

%% mu = 0 condition
%Find A^m: the set of nodes connected to m SDNs 
[y,m,m_ind] =sort_by_sdn(A,s,0); 
a = (27/4*m^2)^(1/3); %param value to make g^m root a minimum 
%calculate c (length(m_ind)xm) where c_ij= number of neighbors of node i
%connected to excatly j SDNs
c = zeros(length(m_ind),m);
v=zeros(m,1);
for i=1:m
    x = A * (y==i); %number of neighbors connected to i SDNs
    c(:,i) = x(m_ind); %Restrict to only nodes that are in A^m
    
    % calculate v: the left most root of g^i= v^3-av+i
    r = real(roots([1 -a i]));
    v(i)=min(r(r>0));
end
%for v_m since double root give exact expression
v(m)= (m/2)^(1/3);
c(:,m)=c(:,m)-sum(A(:,m_ind)).'; %subtract degree from last column 
h=c*v;
[h_max,ind] = max(h);
new_SDN = m_ind(ind);

%check to see if a tie
if sum(h == h_max) > 1
   is_tie(1) = 1;
   return
end
s(new_SDN) = 1; %add new SDN

%% mu = 1 condition 
[~,~,m_ind] =sort_by_sdn(A,s,1);
if m_ind ~= new_SDN %check if selected node to switch branches is the new SDN
    branch_up = 0;
end
if length(m_ind) > 1  %check if tie 
    is_tie(2) = 1;
    return
end
end
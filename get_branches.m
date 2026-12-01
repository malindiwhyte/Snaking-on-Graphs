function [num_branches,is_tie] = get_branches(A,SDN)
%This function calculates the number of branches (i.e. the number of nodes
%recruited to the stable branch). Terminates if there is not a unique node
%that meets condition for recruitement (at mu=0 or mu=1 bifurcation). 
%called by: fixed_p
%INPUT
% A: adjacancy matrix of the graph
% SDN:label of the initial excited node 
%OUTPUT
% num_branches: the number of branches in snaking diagram; the total number
% of nodes recruited to stable branch (including initial SDN; if terminates
% due to tie does not include final node) 
%is_tie: a 2x1 binary vector indicating if terminated because 
% there is a tie for the recruitment condition at  mu=0 (first entry) 
% or mu=1 (second entry) bifurcation

N = width(A);

%randomly choose excited node
%SDN = randi(N);

%binary vector: 1 if SDN 0 if not
s = zeros(N,1);
s(SDN)=1;

%stores label of nodes that get excicted from first to last
excite_order = zeros(N,1);
excite_order(1)=SDN; %store intial SDN

num_branches = sum(s);
for i=1:N
    [new_SDN,is_tie, branch_up] = get_excited_node(A,s);
    if sum(is_tie) > 0
        break
    else
        excite_order(i+1) = new_SDN; % record the excited node
        s(new_SDN) = 1; % update the state of the excited node
    end
    num_branches = sum(s);
    if branch_up == 0
        break
    end
end

end
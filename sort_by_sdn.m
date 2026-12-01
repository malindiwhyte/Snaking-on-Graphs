function [y,m,m_ind] = sort_by_sdn(A,s,mu)
%This function (called by get_excited_node) sorts the nodes in the graph
%into the sets A_m as defined in THM 1 
% INPUT: 
% A adjacency matrix (NxN)
% s binary vector (Nx1), s_i=1 i is SDN 0 o.w.
% mu 0 or 1 
% RETURNS:
% y Nx1 vector where y_i = number of SDNs node i is connected to (for mu=
% 0)
% m_ind the indices of all nodes connected to m nodes
p=(ones(size(s))-s).';% binary vector (1xN) for if not SDN
B=(s*p+(s*p).'); %B_ij 1 if (i,j) connection between a SDN and non-SDN 0 o.w.
v=sum(A.*B)'; %number of neighbors from other branch  

%find non-SDN connected to most SDNs
if mu == 0
    v_nonSDN = v.*p'; %restrict to only non-SDNs
    [m,~]=max(v_nonSDN);
    m_ind=find(v_nonSDN==m);
end
y = zeros(length(A),1);
y(s==0) = v(s==0); %number of SDNs non-SDN connected to
y(s==1) = sum(A(s==1,:),2)-v(s==1); %number of SDN SDN connected too

if mu == 1  %find SDN connected to most non-SDNs
    v_SDN =  v.*s; %restrict to SDNs
    [m,~]=max(v_SDN);
    m_ind=find(v_SDN==m);    
end


end
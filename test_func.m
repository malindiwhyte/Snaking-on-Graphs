function test_func(N)

for i= 1:N
    %n = randi(95)+5; %size of graph
    n = 50;
    %p = (rand + .1)/1.1;
    p = .5;
    A=zeros(n,n);
    while true
        A = triu(rand(n) < p, 1);
        A = A + A';
       %connectivity check
        if max(conncomp(graph(A))) == 1
            break;
        end
    end
    SDN = randi(n);
    num_branches_cont = continuation(A,SDN,0);
    [num_branches, is_tie ]= get_branches(A,SDN);
    if any(is_tie == 1)
        disp('Tie detected');
        continue;
    end
    if num_branches - 2 ~= num_branches_cont
        disp(i)
        break;
    end
end

disp('Complete')
end
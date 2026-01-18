function [alpha_list, d_list] = attack_bound(epoch, params, bound_curr,bound_bar)

alpha_list = zeros(params.N,1);
d_list = zeros(params.N,1);

%case 1: 当前是攻击time isntant，dt=0.1
if (mod(epoch - 2, 5) == 0)
    d_list(1)= bound_curr+1;
    alpha_list(1) = 1;
else
    k = mod(epoch - 2, 5)+1; %攻击之后的第k步，5-k步是下一次攻击发生
    d_list(k) = bound_bar;
    alpha_list(k) = 1;
end




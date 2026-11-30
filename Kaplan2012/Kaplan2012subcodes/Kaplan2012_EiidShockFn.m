function [epsilon_grid,pi_epsilon]=Kaplan2012_EiidShockFn(sigma_epsilon, n_epsilon)

% Note: hardcoded that n_epsilon must be odd number

if sigma_epsilon==0 % discretizeAR1_FarmerToda() fails for zero std dev of innovations
    epsilon_grid=linspace(-0.3,0.3,n_epsilon)';
    pi_epsilon=zeros(n_epsilon,1);
    pi_epsilon((n_epsilon+1)/2)=1; % Put all the mass on value of zero
else
    [epsilon_grid, pi_epsilon]=discretizeAR1_FarmerToda(0,0,sigma_epsilon,n_epsilon);
    pi_epsilon=pi_epsilon(1,:)'; % Is iid
end


end
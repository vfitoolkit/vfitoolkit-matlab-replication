function F=Kaplan2012_ReturnFn(h,aprime,a,z,hbar,epsilon,phi,alpha,gamma,chi,sigma,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,alowerbar,pension,Jr,agej)

Raftertax=(1+(R-1)*(1-tau_a)); % line 75 of SetParameters.f90; eqn on pg 476 of article is presumably incorrect

Rannuity=Raftertax/sjlag; % To implement assumption that there are annuities against survival risk
               % Note that sj=1 prior to retirement
               % Note that this 'divide by last period sj' is going to
               % essentially cancel with the sj in the Consumption Euler Eqn (in form of the
               % discount factor), as get essentially:
               % c_t<=beta*sj*Rannuity_t+1[E(c_t+1)], and sj cancels with
               % the divided by sj that is in Rannuity (t+1 and lag mean it is same sj)
         
if agej<Jr
    w=exp(kappa_j+alpha+z+epsilon);
    
    laborearnings=w*h*hbar;
    
    laborincometax=tau_l0+laborearnings-tau_l1*(laborearnings^(1+tau_l2))/(1+tau_l2); % Eqn 14, Appendix E of Kaplan (2012)
    
    c=(Rannuity*a+laborearnings-laborincometax-aprime)/(1+tau_c);
else
    c=(Rannuity*a+pension-aprime)/(1+tau_c);
end

F=-Inf;
if c>0
    F=(c^(1-gamma))/(1-gamma)-phi*(((hbar^chi)*h)^(1+sigma))/(1+sigma);
end

if aprime<alowerbar % Borrowing contraint
    F=-Inf;
end

end
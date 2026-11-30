function c=Kaplan2012_ConsumptionFn(h,aprime,a,z,hbar,epsilon,alpha,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,pension,Jr,agej)
% Consumption implied by the budget constraint in Kaplan (2012). Mirrors
% the formula inside Kaplan2012_ReturnFn so that FnsToEvaluate.consumption
% produces the same c that enters flow utility.
%
% Working age (agej<Jr):
%   c = (Rannuity*a + earnings - tax(earnings) - aprime) / (1 + tau_c)
% Retirement (agej>=Jr):
%   c = (Rannuity*a + pension - aprime) / (1 + tau_c)
%
% Rannuity = (1 + (R-1)*(1-tau_a)) / sjlag encodes the after-tax gross
% return plus perfect-annuity insurance against survival risk (dividing
% by sjlag mirrors line 5 of Kaplan2012_ReturnFn).

Raftertax=1+(R-1)*(1-tau_a);
Rannuity=Raftertax/sjlag;

if agej<Jr
    w=exp(kappa_j+alpha+z+epsilon);
    laborearnings=w*h*hbar;
    laborincometax=tau_l0+laborearnings-tau_l1*(laborearnings^(1+tau_l2))/(1+tau_l2);
    c=(Rannuity*a+laborearnings-laborincometax-aprime)/(1+tau_c);
else
    c=(Rannuity*a+pension-aprime)/(1+tau_c);
end

end

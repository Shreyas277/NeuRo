params.tau_e = 1.     ;
params.a_E = 1.2     ;
params.theta_E = 2.8  ;
params.tau_i = 2.0   ;
params.a_I = 1.0      ;
params.theta_I = 4.0;

params.wee = 9.   ;
params.wei = 4.   ;
params.wie = 13.  ;
params.wii = 11.  ;

params.I_ext_E = 0.1 ;
params.I_ext_I = 0.15  ; 
params.T = 50.       ;
params.dt = .1       ;
params.rE_init = 0.29;
params.rI_init = 0.5;

t = 0.1:params.dt:params.T;
% [t,X]=ode23(@(t,X)wilson_cowman(params,X),tspan,[params.rE_init,params.rI_init]);
[rE,rI]=ode_solver(params);
V_i= params.wee*rE - params.wei*rI + params.I_ext_E;
figure(1);
plot(t,rE,'r',LineWidth=2);
hold on;
plot(t,rI,'b',LineWidth=2)
hold off;
legend('Excitatory','Inhibitory')

figure(2);
plot(t,V_i,'r',LineWidth=2);
ylabel('Potential')
xlabel('time')
title('EEG')

figure(3);
h=@(rE,rI) (1/params.tau_e)*(-rE + FI(params.a_E,params.wee*rE - params.wei*rI + params.I_ext_E,params.theta_E));
fimplicit(h,[-0.2 1.2 -0.1 0.82],LineWidth=2,Color='r')
grid on
hold on;
h=@(rE,rI) (1/params.tau_i)*(-rI + FI(params.a_I,params.wie*rE - params.wii*rI + params.I_ext_I,params.theta_I));
fimplicit(h,[-0.2 1.2 -0.1 0.82],LineWidth=2,Color='b')
xlabel('rE')
ylabel('rI')

%phase plane analysis
List=[0.4,0.4; 0.2,0.6; 0.8,0.7; 0.8,0.2;0.4,0.1;0.15,0.02;0.25,0.05;0.01,0.1;1.1,0.6;1.1,0.1;0.5,0.7;0.6,0.5;1,0.8;0.03,0.01;0.3,0.15];
for i=1:length(List)
    params.rE_init=List(i,1);
    params.rI_init=List(i,2);
    [rE,rI]=ode_solver(params);
    plot(params.rE_init,params.rI_init,'o')
    plot(rE,rI,LineWidth=2,LineStyle=":");
end
hold off;



function [rE,rI]=ode_solver(params)
range_t=params.T/params.dt;
rE=zeros(range_t-1,1);
rI=zeros(range_t-1,1);
for i=1:range_t
    if i==1
        drE=(params.dt/params.tau_e)*(-params.rE_init + FI(params.a_E,params.wee*params.rE_init - params.wei*params.rI_init + params.I_ext_E,params.theta_E));
        drI=(params.dt/params.tau_i)*(-params.rI_init + FI(params.a_I,params.wie*params.rE_init - params.wii*params.rI_init + params.I_ext_I,params.theta_I));
        rE(i)=params.rE_init + drE;
        rI(i)=params.rI_init + drI;
    else
        drE=(params.dt/params.tau_e)*(-rE(i-1) + FI(params.a_E,params.wee*rE(i-1) - params.wei*rI(i-1) + params.I_ext_E,params.theta_E));
        drI=(params.dt/params.tau_i)*(-rI(i-1) + FI(params.a_I,params.wie*rE(i-1) - params.wii*rI(i-1) + params.I_ext_I,params.theta_I));
        rE(i)=rE(i-1)+drE;
        rI(i)=rI(i-1)+drI;
    end

end

end

function g=FI(a,x,theta)
g=1/(1+exp(-a*(x-theta)));
end

function inverse=F_inv(a,y,theta)
inverse=theta+(1/a)*(ln(y/(1-y)));
end

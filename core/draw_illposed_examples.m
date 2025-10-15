% draws two examples  of Inverse Laplace Transform ill-posedness 

xx1 = [0.001:0.001:2];
yy1 = [0.001:0.001:4];
xx2 = [0:0.01:16];
yy2 = [0:0.01:8];

%%% First example, vanishing peak
%%% f1[q,w](t) = w * q * e^(-q * sqrt(t)) 
%f1  = @(t) w*q/2./sqrt(pi*t.^3) .* exp(-q^2/4./t);
%Lf1 = @(s) w*exp(-a*sqrt(s));

% version a with w=1, q=1
f1_a  = @(t) 0.5./sqrt(pi*t.^3) .* exp(-0.25./t);
Lf1_a = @(s) exp(-sqrt(s));

% version b with parameters
% q1 = 0.385; w1 = 0.15;
q1 = 0.385;
w1 = 0.15; 
f1_b  = @(t) w1*q1/2./sqrt(pi*t.^3) .* exp(-q1^2/4./t);
Lf1_b = @(s) w1*exp(-q1*sqrt(s));

%%% Second example, sine 
%%% f2[q,w](t) = w * sin(q*t)
%f2  = @(t) w*sin(q*t);
%Lf2 = @(s) q*w./(s.^2+q^2); 

% version a with w=1, q=1
f2_a  = @(t) sin(t);
Lf2_a = @(s) 1./(s.^2+1); 

% version b with parameters
% q2=6 and w2=1 
% q2=3 and w2=0.3 really aesthetic choice
% to see ill-posedness, make q2 grow with fixed w2=1
q2 = 6; 
w2 = 1; 
f2_b  = @(t) w2*sin(q2*t);
Lf2_b = @(s) q2*w2./(s.^2+q2^2); 

%%% compute values of the functions
z_f1_a  =  f1_a(xx1);
z_Lf1_a = Lf1_a(yy1);
z_f1_b  =  f1_b(xx1);
z_Lf1_b = Lf1_b(yy1);

z_f2_a  =  f2_a(xx2);
z_Lf2_a = Lf2_a(yy2);
z_f2_b  =  f2_b(xx2);
z_Lf2_b = Lf2_b(yy2);

%%% plot
fig1 = figure(1);
clf;

choose_illposed_example = 1;

par_LW = 1.7;
par_FS = 18;
pas_FS = 16;

switch choose_illposed_example
    case 1
        name_param = sprintf('$w=%1.2f$, $q=%1.3f$', w1, q1);
        subplot(2,1,1)
        plot(xx1, z_f1_a,'b--','LineWidth',par_LW,'DisplayName','$w=1$, $q=1$')
        hold on
        plot(xx1, z_f1_b,'r-','LineWidth',par_LW,'DisplayName',name_param)
        title('Plot of $f_1$','Interpreter','latex','FontSize',par_FS)
        legend('Location','NorthEast','Interpreter','latex','FontSize',pas_FS)

        subplot(2,1,2)
        plot(yy1, z_Lf1_a,'b--','LineWidth',par_LW,'DisplayName','$w=1$, $q=1$')
        hold on
        plot(yy1, z_Lf1_b,'r-','LineWidth',par_LW,'DisplayName',name_param)
        title('Plot of $\widehat{f_1}$','Interpreter','latex','FontSize',par_FS)
        legend('Location','NorthEast','Interpreter','latex','FontSize',pas_FS)
        
    case 2
        name_param = sprintf('$w=%1d$, $q=%1d$', w2, q2);
        subplot(2,1,1)
        plot(xx2, z_f2_a,'b--','LineWidth',par_LW,'DisplayName','$w=1$, $q=1$')
        hold on
        plot(xx2, z_f2_b,'r-','LineWidth',par_LW,'DisplayName',name_param)
        title('Plot of $f_2$','Interpreter','latex','FontSize',par_FS)
        legend('Location','SouthEast','Interpreter','latex','FontSize',pas_FS)

        subplot(2,1,2)
        plot(yy2, z_Lf2_a,'b--','LineWidth',par_LW,'DisplayName','$w=1$, $q=1$')
        hold on
        plot(yy2, z_Lf2_b,'r-','LineWidth',par_LW,'DisplayName',name_param)
        title('Plot of $\widehat{f_2}$','Interpreter','latex','FontSize',par_FS)
        legend('Location','NorthEast','Interpreter','latex','FontSize',pas_FS)
    case 3
        plot(xx2, z_f2_a,'b-')
        title('Plot of $f_2$ with $w=1$, $q=1$','Interpreter','latex','FontSize',16)
    case 4
        plot(yy2, z_Lf2_a,'b-')
        title('Plot of $\widehat{f_2}$ with $w=1$, $q=1$','Interpreter','latex','FontSize',16)
end

switch choose_illposed_example
    case {1}
        set(fig1,'Position',[0 300 1100 600]) 
    case {2}
        set(fig1,'Position',[0 300 1100 600]) 
end




clc; clear; close all;
% RUNGE-KUTTA DE 4o ORDEN PARA dx/dt = x^2
f = @(t,x) x.^2;
xex = @(t) 1./(2-t);
t0 = 0;
tf = 1;
x0 = 0.5;
h = [0.1 0.01 0.001 0.0001];
figure;
hold on;
grid on;
tex = linspace(t0,tf,1000);
plot(tex,xex(tex),'k','LineWidth',3);
legendas = {'Exacta'};
estilos = {'ro-','b*-','g^-','ms-'};
fprintf('             METODO DE RUNGE-KUTTA DE 4o ORDEN\n');
fprintf('---------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s\n','h','x_aprox(tf)','x_exacta(tf)','error');
fprintf('---------------------------------------------------------------\n');
for m = 1:length(h)
    hi = h(m);
    N = round((tf-t0)/hi);
    t = zeros(1,N+1);
    x = zeros(1,N+1);
    t(1) = t0;
    x(1) = x0;
    for i = 1:N
        tn = t(i);
        xn = x(i);
        k1 = f(tn,xn);
        k2 = f(tn + hi/2, xn + (hi/2)*k1);
        k3 = f(tn + hi/2, xn + (hi/2)*k2);
        k4 = f(tn + hi,   xn + hi*k3);
        x(i+1) = xn + (hi/6)*(k1 + 2*k2 + 2*k3 + k4);
        t(i+1) = tn + hi;
    end
    xe = xex(tf);
    err = abs(xe - x(end));
    fprintf('%8.4f %18.10f %18.10f %18.2e\n',hi,x(end),xe,err);
    plot(t,x,estilos{m},'LineWidth',1.2);
    legendas{end+1} = ['RK4 h=' num2str(hi)];
end
fprintf('---------------------------------------------------------------\n');
xlabel('t');
ylabel('x(t)');
title('Metodo de Runge-Kutta de 4o orden: dx/dt = x^2,  x(0)=0.5');
legend(legendas,'Location','northwest');
hold off;
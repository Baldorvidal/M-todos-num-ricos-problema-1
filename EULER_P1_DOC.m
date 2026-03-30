clc; clear; close all;
f = @(t,x) x.^2;
t0 = 0; tf = 1; x0 = 0.5;
h = [0.1 0.01 0.001 0.0001];
tex = linspace(t0, tf, 1000);
xex = 1./(2-tex);
figure; hold on; grid on;
plot(tex, xex, 'k-', 'LineWidth', 3);
legendText = {'Exacta'};
estilos = {'ro-','b*-','g^-','ms-'};
fprintf('       METODO DE EULER\n');
fprintf('-----------------------------------------------\n');
fprintf('%8s %15s %15s %15s\n','h','x_aprox','x_exacta','error');
fprintf('-----------------------------------------------\n');
for j = 1:length(h)
    hi = h(j);
    N = (tf - t0)/hi;
    t = zeros(1,N+1);
    x = zeros(1,N+1);
    t(1) = t0; x(1) = x0; i = 0;
    while i < N
        x_n = x(i+1) + hi*f(t(i+1),x(i+1));
        t_n = t(i+1) + hi;
        x(i+2) = x_n;
        t(i+2) = t_n;
        i = i + 1;
    end
    xe = 1/(2 - tf);
    err = abs(xe - x(end));

    fprintf('%8.4f %15.8f %15.8f %15.2e\n',hi,x(end),xe,err);

    plot(t,x,estilos{j},'LineWidth',1.2);
    legendText{end+1} = ['Euler h=' num2str(hi)];
end
fprintf('-----------------------------------------------\n');
xlabel('t'); ylabel('x(t)');
title('Euler: dx/dt = x^2, x(0)=0.5');
legend(legendText,'Location','northwest');
hold off;
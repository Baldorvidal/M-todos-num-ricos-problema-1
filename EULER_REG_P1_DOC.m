clc; clear; close all;
f = @(t,x) x.^2;
xexacta = @(t) 1./(2-t);
t0 = 0;
tf = 1;
x0 = 0.5;
hVec = [0.1 0.01 0.001 0.0001];
tol = 1e-8;
maxIter = 50;
figure;
hold on;
grid on;
tex = linspace(t0, tf, 1000);
plot(tex, xexacta(tex), 'k', 'LineWidth', 2);
legendas = {'Exacta'};
estilos = {'ro-','b*-','g^-','ms-'};
fprintf('              METODO DE EULER REGRESIVO\n');
fprintf('-------------------------------------------------------------------\n');
fprintf('%8s %18s %18s %18s\n', 'h', 'x_aprox(tf)', 'x_exacta(tf)', 'error');
fprintf('-------------------------------------------------------------------\n');
for m = 1:length(hVec)
    h = hVec(m);
    N = round((tf - t0)/h);
    t = zeros(1,N+1);
    x = zeros(1,N+1);
    t(1) = t0;
    x(1) = x0;
    for i = 1:N
        tn1 = t(i) + h;
        xn = x(i);
        x(i+1) = newtonEulerRegresivo(f, tn1, xn, h, tol, maxIter);
        t(i+1) = tn1;
    end
    xe = xexacta(tf);
    err = abs(xe - x(end));
    fprintf('%8.4f %18.10f %18.10f %18.2e\n', h, x(end), xe, err);
    plot(t, x, estilos{m}, 'LineWidth', 1.2);
    legendas{end+1} = ['Euler regresivo h=' num2str(h)];
end
fprintf('-------------------------------------------------------------------\n');
xlabel('t');
ylabel('x(t)');
title('Metodo de Euler regresivo para dx/dt = x^2,  x(0)=0.5');
legend(legendas, 'Location', 'northwest');
hold off;
function xn1 = newtonEulerRegresivo(f, tn1, xn, h, tol, maxIter)
    g = @(z) z - xn - h*f(tn1,z);
    z = xn;
    for k = 1:maxIter
        dz = 1e-8*max(1,abs(z));
        gp = (g(z+dz) - g(z-dz)) / (2*dz);
        if abs(gp) < 1e-14
            error('La derivada de g(z) es muy pequena en Newton-Raphson.');
        end
        znew = z - g(z)/gp;
        if abs(znew - z) < tol
            xn1 = znew;
            return;
        end
        z = znew;
    end
    xn1 = znew;
end
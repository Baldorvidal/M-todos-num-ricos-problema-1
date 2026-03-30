clc; clear; close all;

f = @(t,y) y.^2;
yex = @(t) 1./(2-t);

t0 = 0; tf = 1; y0 = 0.5;
H = [0.1 0.01 0.001 0.0001];

fprintf('\n   METODO DE HEUN (EULER MEJORADO / PREDICTOR-CORRECTOR)\n');
fprintf('---------------------------------------------------------------\n');
fprintf('   h        y_aprox(tf)       y_exacta(tf)         error\n');
fprintf('---------------------------------------------------------------\n');

figure;
hold on;
grid on;

tt = linspace(t0,tf,1000);
plot(tt,yex(tt),'k','LineWidth',2);

legendas = {'Exacta'};

for m = 1:length(H)

    h = H(m);
    N = round((tf-t0)/h);

    t = zeros(N+1,1);
    y = zeros(N+1,1);

    t(1) = t0;
    y(1) = y0;

    for i = 1:N
        yp = y(i) + h*f(t(i),y(i));  % Predictor de Euler

        y(i+1) = y(i) + (h/2)*( ...
                 f(t(i),y(i)) + ...
                 f(t(i)+h,yp) );      % Corrector trapezoidal

        t(i+1) = t(i) + h;
    end

    y_exact = yex(tf);
    error = abs(y_exact - y(end));

    fprintf('%7.4f   %14.10f   %14.10f   %10.2e\n', h, y(end), y_exact, error);

    plot(t,y,'LineWidth',1.5);
    legendas{end+1} = sprintf('h = %.4f',h);
end

fprintf('---------------------------------------------------------------\n');

title('Metodo de Predictor - Corrector');
xlabel('t');
ylabel('y(t)');
legend(legendas,'Location','best');
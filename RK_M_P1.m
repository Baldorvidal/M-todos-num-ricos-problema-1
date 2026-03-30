clc; clear; close all;

f = @(t,y) y.^2;
yex = @(t) 1./(2-t);

t0 = 0; tf = 1; y0 = 0.5;
H = [0.1 0.01 0.001 0.0001];

fprintf('\n         METODO DE RUNGE-KUTTA-MERSON\n');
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
        k1 = h*f(t(i),y(i));
        k2 = h*f(t(i)+h/3, y(i)+k1/3);
        k3 = h*f(t(i)+h/3, y(i)+k1/6+k2/6);
        k4 = h*f(t(i)+h/2, y(i)+k1/8+3*k3/8);
        k5 = h*f(t(i)+h, y(i)+k1/2-3*k3/2+2*k4);

        y(i+1) = y(i) + k1/6 + 2*k4/3 + k5/6;
        t(i+1) = t(i) + h;
    end

    y_exact = yex(tf);
    error = abs(y_exact - y(end));

    fprintf('%7.4f   %14.10f   %14.10f   %10.2e\n', h, y(end), y_exact, error);

    plot(t,y,'LineWidth',1.5);
    legendas{end+1} = ['h = ', num2str(h)];
end

fprintf('---------------------------------------------------------------\n');

title('Metodo de Runge-Kutta-Merson');
xlabel('t');
ylabel('y(t)');
legend(legendas,'Location','best');
clc; clear; close all;

f = @(t,y) y.^2;
yex = @(t) 1./(2-t);

t0 = 0; tf = 1; y0 = 0.5;
H = [0.1 0.01 0.001 0.0001];

fprintf('\n      ADAMS-MOULTON DE 4o ORDEN\n');
fprintf('---------------------------------------------------------------\n');
fprintf('   h        y_aprox(tf)       y_exacta(tf)         error\n');
fprintf('---------------------------------------------------------------\n');

figure; hold on; grid on;
tt = linspace(t0,tf,1000);
plot(tt,yex(tt),'k','LineWidth',2);
legendas = {'Exacta'};

for m = 1:length(H)

    h = H(m);
    N = round((tf-t0)/h);

    t = zeros(N+1,1);
    y = zeros(N+1,1);

    t(1)=t0; y(1)=y0;

    % --------------------------
    % ARRANQUE CON RK4 (3 pasos)
    % --------------------------
    for i = 1:3
        k1 = f(t(i),y(i));
        k2 = f(t(i)+h/2, y(i)+h*k1/2);
        k3 = f(t(i)+h/2, y(i)+h*k2/2);
        k4 = f(t(i)+h, y(i)+h*k3);

        y(i+1) = y(i) + (h/6)*(k1+2*k2+2*k3+k4);
        t(i+1) = t(i)+h;
    end

    % --------------------------
    % ADAMS-MOULTON 4
    % --------------------------
    for i = 4:N
        t(i+1) = t(i)+h;

        fn   = f(t(i),y(i));
        fn1  = f(t(i-1),y(i-1));
        fn2  = f(t(i-2),y(i-2));
        fn3  = f(t(i-3),y(i-3));

        % Predictor (AB4)
        yp = y(i) + (h/24)*(55*fn - 59*fn1 + 37*fn2 - 9*fn3);

        % Corrector (AM4)
        y(i+1) = y(i) + (h/24)*(9*f(t(i+1),yp) + 19*fn - 5*fn1 + fn2);
    end

    y_exact = yex(tf);
    error = abs(y_exact - y(end));

    fprintf('%7.4f   %14.10f   %14.10f   %10.2e\n', h, y(end), y_exact, error);

    plot(t,y,'LineWidth',1.5);
    legendas{end+1} = sprintf('h = %.4f',h);
end

fprintf('---------------------------------------------------------------\n');

title('Adams-Moulton 4o Orden');
xlabel('t'); ylabel('y(t)');
legend(legendas,'Location','best');
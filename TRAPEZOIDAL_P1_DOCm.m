clc; clear; close all;

f = @(t,y) y.^2;
df = @(t,y) 2*y;
yex = @(t) 1./(2-t);

t0 = 0; tf = 1; y0 = 0.5;
H = [0.1 0.01 0.001 0.0001];

tol = 1e-10;
maxIter = 100;

fprintf('\n            METODO TRAPEZOIDAL\n');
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
        t(i+1) = t(i) + h;

        yn = y(i);
        tn = t(i);
        tnp1 = t(i+1);

        g  = @(z) z - yn - (h/2)*(f(tn,yn) + f(tnp1,z));
        dg = @(z) 1 - (h/2)*df(tnp1,z);

        z = yn + h*f(tn,yn);

        for k = 1:maxIter
            znew = z - g(z)/dg(z);
            if abs(znew-z) < tol
                z = znew;
                break;
            end
            z = znew;
        end

        y(i+1) = z;
    end

    y_exact = yex(tf);
    error = abs(y_exact - y(end));

    fprintf('%7.4f   %14.10f   %14.10f   %10.2e\n', h, y(end), y_exact, error);

    plot(t,y,'LineWidth',1.5);
    legendas{end+1} = sprintf('h = %.4f',h);
end

fprintf('---------------------------------------------------------------\n');

title('Metodo Trapezoidal');
xlabel('t');
ylabel('y(t)');
legend(legendas,'Location','best');
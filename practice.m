t = @(t) t;
H = zeros(6);

H(4,4) = 2 * (6^2) * (1 - 0);
H(4,5) = 2*integral(@(t) 6*24*t, 0, 1);
H(4,6) = 2*integral(@(t) 6*60*t.^2, 0, 1);

H(5,4) = H(4,5);
H(5,5) = 2*integral(@(t) (24*t).^2, 0, 1);
H(5,6) = 2*integral(@(t) (24*t).*(60*t.^2), 0, 1);

H(6,4) = H(4,6);
H(6,5) = H(5,6);
H(6,6) = 2*integral(@(t) (60*t.^2).^2, 0, 1);

f = zeros(6,1);

Aeq = [1,1,1,1,1,1; 1,0,0,0,0,0; 0,1,0,0,0,0; 0,1,2,3,4,5; 1, 0.5, 0.25, 0.125, 0.0625, 0.03125];
beq = [1; 0; 0; 0; 2/5]

x = quadprog(H,f,[],[],Aeq,beq)

tt = linspace(0, 1, 400);

% p(t) = x1 + x2*t + x3*t^2 + x4*t^3 + x5*t^4 + x6*t^5
p = x(1) + x(2)*tt + x(3)*tt.^2 + x(4)*tt.^3 + x(5)*tt.^4 + x(6)*tt.^5;

% p'(t)
v = x(2) + 2*x(3)*tt + 3*x(4)*tt.^2 + 4*x(5)*tt.^3 + 5*x(6)*tt.^4;

% p''(t)
a = 2*x(3) + 6*x(4)*tt + 12*x(5)*tt.^2 + 20*x(6)*tt.^3;

figure
subplot(3,1,1)
plot(tt, p, 'LineWidth', 1.5)
grid on
ylabel('p(t)')

subplot(3,1,2)
plot(tt, v, 'LineWidth', 1.5)
grid on
ylabel('p''(t)')

subplot(3,1,3)
plot(tt, a, 'LineWidth', 1.5)
grid on
ylabel('p''''(t)')
xlabel('t')
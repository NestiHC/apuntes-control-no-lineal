clear;
clc;
close all;
%[text] 1\. Definicion del sistema
A = [ 0  1;
    -1 -2];

C = [1 0];

n = size(A,1);
p = size(C,1);

D = 1;
%[text] 2\. Parametros de diseño
alpha = 1;
mu = 20;
%[text] 3\. Observabilidad
Ob = obsv(A,C);

disp('Matriz de observabilidad:'); %[output:502f3826]
disp(Ob); %[output:40fa5ae7]

if rank(Ob) == n %[output:group:428c0e66]
    disp('El sistema lineal es observable.'); %[output:5d01e590]
else
    error('El sistema lineal no es observable.');
end %[output:group:428c0e66]
%[text] 4\. Definicion de las variables LMI
yalmip('clear');

P = sdpvar(n,n,'symmetric');
F = sdpvar(n,p,'full');
E = sdpvar(1,1);
%[text] 5\. LMI principal
Q11 = P*A + A'*P ...
    - F*C - C'*F' ...
    + 2*alpha*P;

Q = [Q11, P;
     P,  -E*eye(n)];
%[text] 6\. Restricciones
tol = 1e-6;

Restricciones = [
    P >= (1+tol)*eye(n)
    E >= tol
    Q <= -tol*eye(2*n)
];
%[text] 7\. Configuracion del solver
options = sdpsettings( ...
    'solver','sedumi', ...
    'verbose',1);
%[text] 8\. Funcion objetivo
Objetivo = [];
%[text] 9\. Resolver el problema de factibilidad
sol = optimize(Restricciones,Objetivo,options); %[output:4d89aff9]

if sol.problem ~= 0
    error('Error en las LMI: %s',sol.info);
end

disp('Se encontro una solucion factible.'); %[output:0c0d5c77]
%[text] 10\. Recuperar matrices
P_sol = value(P);
F_sol = value(F);
epsilon = value(E);
%[text] 11\. Calcular ganancias
KL = P_sol\F_sol;

KN = (mu/2)*(P_sol\C');
%[text] 12\. Mostrar resultados
disp('Matriz P:'); %[output:301256b9]
disp(P_sol); %[output:97ee1374]

disp('Matriz F:'); %[output:744d08af]
disp(F_sol); %[output:852f67fc]

disp('Epsilon:'); %[output:84dedc93]
disp(epsilon); %[output:2b8d1759]

disp('Ganancia lineal KL:'); %[output:1202881d]
disp(KL); %[output:6f9faf72]

disp('Ganancia discontinua KN:'); %[output:6ac1c31d]
disp(KN); %[output:20412293]
%[text] 13\. Verificacion de las LMI
Q11 = P_sol*A + A'*P_sol ...
    - F_sol*C - C'*F_sol' ...
    + 2*alpha*P_sol;

Q = [Q11,   P_sol;
     P_sol, -epsilon*eye(n)];

disp('Valores propios de P:'); %[output:3731ce6b]
disp(eig(P_sol)); %[output:248afa72]

disp('Valores propios de Q:'); %[output:6b2f1901]
disp(eig(Q)); %[output:2c872d16]

disp('Polos de la parte lineal del observador:'); %[output:85c8164a]
disp(eig(A-KL*C)); %[output:4e2abf53]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[output:502f3826]
%   data: {"dataType":"text","outputData":{"text":"Matriz de observabilidad:\n","truncated":false}}
%---
%[output:40fa5ae7]
%   data: {"dataType":"text","outputData":{"text":"     1     0\n     0     1\n\n","truncated":false}}
%---
%[output:5d01e590]
%   data: {"dataType":"text","outputData":{"text":"El sistema lineal es observable.\n","truncated":false}}
%---
%[output:4d89aff9]
%   data: {"dataType":"text","outputData":{"text":"SeDuMi 1.3.7 by AdvOL, 2005-2008 and Jos F. Sturm, 1998-2003.\nAlg = 2: xz-corrector, theta = 0.250, beta = 0.500\neqs m = 6, order n = 7, dim = 21, blocks = 3\nnnz(A) = 17 + 0, nnz(ADA) = 36, nnz(L) = 21\n it :     b*y       gap    delta  rate   t\/tP*  t\/tD*   feas cg cg  prec\n  0 :            5.79E+00 0.000\n  1 :   0.00E+00 1.59E+00 0.000 0.2751 0.9000 0.9000  -0.46  1  1  4.5E+00\n  2 :   0.00E+00 6.45E-02 0.000 0.0406 0.9900 0.9900   0.69  1  1  2.0E-01\n  3 :   0.00E+00 1.98E-02 0.000 0.3066 0.9000 0.9000   0.98  1  1  6.3E-02\n  4 :   0.00E+00 5.82E-03 0.000 0.2941 0.9000 0.9000   0.99  1  1  1.9E-02\n  5 :   0.00E+00 1.65E-03 0.000 0.2832 0.9000 0.9000   1.00  1  1  5.2E-03\n  6 :   0.00E+00 4.52E-04 0.000 0.2740 0.9000 0.9000   1.00  1  1  1.4E-03\n  7 :   0.00E+00 1.20E-04 0.000 0.2662 0.9000 0.9000   1.00  1  1  3.8E-04\n  8 :   0.00E+00 3.12E-05 0.000 0.2594 0.9000 0.9000   1.00  1  1  9.9E-05\n  9 :   0.00E+00 7.91E-06 0.000 0.2536 0.9000 0.9000   1.00  1  1  2.5E-05\n 10 :   0.00E+00 1.96E-06 0.000 0.2484 0.9000 0.9000   1.00  1  1  6.3E-06\n 11 :   0.00E+00 4.79E-07 0.000 0.2437 0.9000 0.9000   1.00  1  1  1.5E-06\n 12 :   0.00E+00 1.15E-07 0.000 0.2396 0.9000 0.9000   1.00  1  1  3.7E-07\n 13 :   0.00E+00 2.70E-08 0.000 0.2358 0.9000 0.9000   1.00  1  1  8.6E-08\n 14 :   0.00E+00 6.28E-09 0.000 0.2323 0.9000 0.9000   1.00  1  1  2.0E-08\n 15 :   0.00E+00 1.44E-09 0.000 0.2292 0.9000 0.9000   1.00  1  1  4.6E-09\n 16 :   0.00E+00 3.26E-10 0.000 0.2263 0.9000 0.9000   1.00  1  1  1.0E-09\n 17 :   0.00E+00 7.28E-11 0.000 0.2236 0.9000 0.9000   1.00  1  1  2.3E-10\n\niter seconds digits       c*x               b*y\n 17      0.5   Inf -6.5603862355e-11  0.0000000000e+00\n|Ax-b| =   1.1e-10, [Ay-c]_+ =   0.0E+00, |x|=  6.8e-11, |y|=  9.1e+00\n\nDetailed timing (sec)\n   Pre          IPM          Post\n6.700E-02    4.270E-01    2.700E-02    \nMax-norms: ||b||=0, ||c|| = 1.000001e+00,\nCholesky |add|=0, |skip| = 0, ||L.L|| = 1.\n","truncated":false}}
%---
%[output:0c0d5c77]
%   data: {"dataType":"text","outputData":{"text":"Se encontro una solucion factible.\n","truncated":false}}
%---
%[output:301256b9]
%   data: {"dataType":"text","outputData":{"text":"Matriz P:\n","truncated":false}}
%---
%[output:97ee1374]
%   data: {"dataType":"text","outputData":{"text":"    3.0478    0.0495\n    0.0495    2.9568\n\n","truncated":false}}
%---
%[output:744d08af]
%   data: {"dataType":"text","outputData":{"text":"Matriz F:\n","truncated":false}}
%---
%[output:852f67fc]
%   data: {"dataType":"text","outputData":{"text":"    5.8323\n    0.1473\n\n","truncated":false}}
%---
%[output:84dedc93]
%   data: {"dataType":"text","outputData":{"text":"Epsilon:\n","truncated":false}}
%---
%[output:2b8d1759]
%   data: {"dataType":"text","outputData":{"text":"    5.5953\n\n","truncated":false}}
%---
%[output:1202881d]
%   data: {"dataType":"text","outputData":{"text":"Ganancia lineal KL:\n","truncated":false}}
%---
%[output:6f9faf72]
%   data: {"dataType":"text","outputData":{"text":"    1.9133\n    0.0178\n\n","truncated":false}}
%---
%[output:6ac1c31d]
%   data: {"dataType":"text","outputData":{"text":"Ganancia discontinua KN:\n","truncated":false}}
%---
%[output:20412293]
%   data: {"dataType":"text","outputData":{"text":"    3.2820\n   -0.0549\n\n","truncated":false}}
%---
%[output:3731ce6b]
%   data: {"dataType":"text","outputData":{"text":"Valores propios de P:\n","truncated":false}}
%---
%[output:248afa72]
%   data: {"dataType":"text","outputData":{"text":"    2.9351\n    3.0695\n\n","truncated":false}}
%---
%[output:6b2f1901]
%   data: {"dataType":"text","outputData":{"text":"Valores propios de Q:\n","truncated":false}}
%---
%[output:2c872d16]
%   data: {"dataType":"text","outputData":{"text":"   -8.7506\n   -8.5931\n   -2.7489\n   -2.5806\n\n","truncated":false}}
%---
%[output:85c8164a]
%   data: {"dataType":"text","outputData":{"text":"Polos de la parte lineal del observador:\n","truncated":false}}
%---
%[output:4e2abf53]
%   data: {"dataType":"text","outputData":{"text":"  -1.9567 + 1.0079i\n  -1.9567 - 1.0079i\n\n","truncated":false}}
%---

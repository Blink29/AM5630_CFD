clc; clear; close all;

load xc.dat
nim1 = length(xc);
ni = nim1 + 1;

load yc.dat
njm1 = length(yc);
nj = njm1 + 1;

load u.dat
u2d = reshape(u,ni,nj)';

load v.dat
v2d = reshape(v,ni,nj)';

xp = zeros(ni,1);
yp = zeros(nj,1);

for i = 2:nim1
    xp(i) = 0.5*(xc(i)+xc(i-1));
end
xp(1) = xc(1);
xp(ni) = xc(nim1);

for j = 2:njm1
    yp(j) = 0.5*(yc(j)+yc(j-1));
end
yp(1) = yc(1);
yp(nj) = yc(njm1);

H = 2;
hA = 0.068*H;
hC = 0.068*H;
T_inlet = 20;
T_right = 50;
u_A = 1;
u_C = 1;
gamma = 1/50;
rho = 1;
Max_Iter = 10000;
tol = 1e-3;

jA_start = 0;
jA_end = 0;

for j = 1:nj
    if u2d(1,j) > 0.7
        if jA_start == 0
            jA_start = j;
        end
        jA_end = j;
    end
end

jC_start = 0;
jC_end = 0;

for j = 1:nj
    if u2d(ni,j) > 0.7
        if jC_start == 0
            jC_start = j;
        end
        jC_end = j;
    end
end

disp('Inlet span in j:')
disp([jA_start jA_end])
disp('Outlet span in j:')
disp([jC_start jC_end])

T_old = zeros(ni,nj);
T_new = zeros(ni,nj);

for k = 1:Max_Iter
    T_old = T_new;
    residual = zeros(ni,nj);

    for j = 2:nj-1

        n = ni-2;
        a = zeros(n,1);
        b = zeros(n,1);
        c = zeros(n,1);
        d = zeros(n,1);

        for i = 2:ni-1

            dx = xc(i)-xc(i-1);
            dy = yc(j)-yc(j-1);
            u_e = 0.5*(u2d(i+1,j)+u2d(i,j));
            u_w = 0.5*(u2d(i,j)+u2d(i-1,j));
            v_n = 0.5*(v2d(i,j+1)+v2d(i,j));
            v_s = 0.5*(v2d(i,j)+v2d(i,j-1));

            F_e = rho*u_e*dy;
            F_w = rho*u_w*dy;
            F_n = rho*v_n*dx;
            F_s = rho*v_s*dx;

            D_e = gamma*dy/(xp(i+1)-xp(i));
            D_w = gamma*dy/(xp(i)-xp(i-1));
            D_n = gamma*dx/(yp(j+1)-yp(j));
            D_s = gamma*dx/(yp(j)-yp(j-1));

            aE = max([ -F_e, D_e-F_e/2, 0 ]);
            aW = max([ F_w, D_w+F_w/2, 0 ]);
            aN = max([ -F_n, D_n-F_n/2, 0 ]);
            aS = max([ F_s, D_s+F_s/2, 0 ]);

            Su = 0;
            aW_bc = 0;
            aE_bc = 0;

            if i == 2
                if j >= jA_start && j <= jA_end
                    dx_w = xp(2)-xc(1);
                    D_wb = gamma*dy/dx_w;
                    F_w = rho*u_A*dy;
                    aW_bc = max([F_w, D_wb+F_w/2, 0]);
                    aW = 0;
                    Su = Su + aW_bc*T_inlet;

                else
                    D_w = 0;
                    F_w = rho*u2d(1,j)*dy;
                    aW = max([ F_w, D_w+F_w/2, 0 ]);
                end
            end

            if i == ni-1
                if j >= jC_start && j <= jC_end
                    F_e = rho*u_C*dy;
                    D_e = 0;
                    aE = max([ -F_e, D_e-F_e/2, 0 ]);
                    aE_bc = 0;
                else
                    dx_e = xc(i)-xp(i);
                    D_e = gamma*dy/dx_e;
                    F_e = rho*u2d(ni,j)*dy;
                    aE_bc = D_e;
                    aE = max([ -F_e, D_e - F_e/2, 0 ]);
                    Su = Su + aE_bc*T_right;
                end
            end

            if j == 2
                F_s = rho*v2d(i,1)*dx;
                D_s = 0;
                aS = max([ F_s, D_s + F_s/2, 0 ]);
            end

            if j == nj-1
                F_n = rho*v2d(i,nj)*dx;
                D_n = 0;
                aN = max([ -F_n, D_n-F_n/2, 0 ]);
            end

            aP = aE+aW+aN+aS+aW_bc+aE_bc+(F_e - F_w)+(F_n - F_s);

            m = i-1;

            a(m) = -aW;
            b(m) = aP;
            c(m) = -aE;

            d(m) = aN*T_new(i,j+1) + aS*T_new(i,j-1) + Su;

            if i == 2
                d(m) = d(m)+aW*T_new(1,j);
            end

            if i == ni-1
                d(m) = d(m)+aE*T_new(ni,j);
            end

            residual(i,j) = abs(aE*T_old(i+1,j)+aW*T_new(i-1,j)+aN*T_old(i,j+1)+aS*T_new(i,j-1)+Su-aP*T_old(i,j));

        end

        for m = 2:n
            factor = a(m)/b(m-1);
            b(m) = b(m) - factor*c(m-1);
            d(m) = d(m) - factor*d(m-1);
        end

        T_new(ni-1,j) = d(n)/b(n);

        for m = n-1:-1:1
            i = m+1;
            T_new(i,j) = (d(m)-c(m)*T_new(i+1,j))/b(m);
        end

    end

    T_new(1,jA_start:jA_end) = T_inlet;

    for j = 2:nj-1
        if j < jA_start || j > jA_end
            T_new(1,j) = T_new(2,j);
        end
    end

    T_new(ni,jC_start:jC_end) = T_new(ni-1,jC_start:jC_end);
    T_new(ni,jC_end+1:nj-1) = T_right;
    T_new(2:ni-1,1) = T_new(2:ni-1,2);
    T_new(2:ni-1,nj) = T_new(2:ni-1,nj-1);

    total_residual = sum(residual,"all");
    f = rho * u_A * hA * abs(20 - mean(T_new(ni,jC_start:jC_end)));
    error = total_residual / f;

    if (error < tol)
        fprintf("Solution converged at iteration %d\n",k);
        break;
    end
end

[~, jmid] = min(abs(yc - mean(yc)));
midline_data = [xc(:), T_new(2:end,jmid)];
writematrix(midline_data, 'midline_TDMA.dat', 'Delimiter', 'tab');

figure
contourf(xp, yp, T_new', 40, 'LineColor', 'none')
viridisMap = [
    0.267 0.005 0.329
    0.283 0.141 0.458
    0.254 0.265 0.530
    0.207 0.372 0.553
    0.164 0.471 0.558
    0.128 0.567 0.551
    0.196 0.658 0.486
    0.431 0.733 0.361
    0.709 0.804 0.243
    0.993 0.906 0.144
];

colormap(interp1(linspace(0,1,size(viridisMap,1)),viridisMap, linspace(0,1,256)))

clim([min(T_inlet,T_right) max(T_inlet,T_right)])

cb = colorbar;
cb.Label.String = 'Temperature';
xlabel('x')
ylabel('y')
title(sprintf('Temperature Contour (TDMA) \epsilon = %.1e', tol))
axis equal

Q_inlet = 0;
Q_outlet = 0;
Q_right = 0;


for j = jA_start:jA_end
    dy = yc(j)-yc(j-1);
    dx_w = xp(2)-xc(1);
    T_cell = T_new(2,j);
    Q_inlet = Q_inlet - rho*u_A*T_inlet*dy;
    Q_inlet = Q_inlet + gamma*(T_cell-T_inlet)*dy/dx_w;
end

for j = jC_start:jC_end
    dy = yc(j)-yc(j-1);
    T_out = T_new(ni,j);
    Q_outlet = Q_outlet + rho*u_C*T_out*dy;
end

Q_left = 0;

for j = 2:nj-1
    if j < jC_start || j > jC_end
        dy = yc(j)-yc(j-1);
        dx_e = xc(ni-1)-xp(ni-1);
        T_cell = T_new(ni-1,j);
        Q_right = Q_right - gamma*(T_right-T_cell)*dy/dx_e;
    end
end

Q_top = 0;
Q_bottom = 0;

Q_net = Q_inlet + Q_outlet + Q_left + Q_right + Q_top + Q_bottom;

fprintf('\nGlobal heat-flux balance:\n');
fprintf('Inlet flux = % .8e\n',Q_inlet);
fprintf('Outlet flux = % .8e\n',Q_outlet);
fprintf('Left wall = % .8e\n',Q_left);
fprintf('Right wall = % .8e\n',Q_right);
fprintf('Top wall = % .8e\n',Q_top);
fprintf('Bottom wall = % .8e\n',Q_bottom);
fprintf('Net flux = % .8e\n',Q_net);
Q_total = abs(Q_inlet) + abs(Q_outlet) + abs(Q_left) + abs(Q_right) + abs(Q_top) + abs(Q_bottom);
imbalance_percent = 100 * abs(Q_net) / Q_total;
fprintf('Net heat-flux imbalance = %.6f%%\n', imbalance_percent);

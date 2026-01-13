% FILE: compare_FEM_vs_TMM_clamped_EXPM.m
% 目的：
%   - FEM (物理坐标 Newmark) 与 TMM (精确 expm 段传递, 固支-固支) 在"分段合力(N)"输入下对比
%   - TMM 阻尼逐阶对齐 FEM 的 Rayleigh 阻尼
%   - 输出：中点 v/w 的时域、PSD、RMS 对比
clear; clc; close all

%% ================== 基本/几何参数（与 FEM 一致） ==================
L_TOTAL   = 1.19;
BIN_COUNT = 250;
BIN_SIZE  = L_TOTAL / BIN_COUNT;
N_ELE     = BIN_COUNT;
N_NODE    = N_ELE + 1;
NDPN      = 4;                % [v, w, θw, θv]
N_DOFG    = N_NODE * NDPN;
N_FREE    = N_DOFG - 8;
MID_NODE  = floor((N_NODE-1)/2);

vidx = [1 4 5 8];
widx = [2 3 6 7];

%% ================== 材料/流体参数（与 FEM 一致） ==================
E_MOD     = 107e9;
RHO_STL   = 8400;
D_INNER   = 0.0;
D_OUTER   = 0.0127;
Iy        = pi*(D_OUTER^4 - D_INNER^4)/64;
Iz        = Iy;
A         = pi*(D_OUTER^2 - D_INNER^2)/4;

RHO_FLUID = 1000;
A_DISP    = pi*(D_OUTER/2)^2;

% TMM 用线质量（结构+附加）
m_line    = RHO_STL*A + RHO_FLUID*A_DISP;   % kg/m

%% ================== 读入分段流体力（每段合力, N） ==================
F      = readmatrix('fluid_forces.txt');   % [t, Fy(1..N), Fz(1..N)]
t      = F(:,1);
Fy_bin = F(:,2:1+BIN_COUNT)   ;      
Fz_bin = F(:,2+BIN_COUNT:end) ;
nstep  = size(F,1);
dt     = t(2)-t(1);

%% ================== -------- 第一部分：FEM 装配 + Newmark -------- ==================
% 自由度映射
dof2free = -ones(N_DOFG,1);
k = 1;
for n = 1:N_NODE
    for loc = 0:NDPN-1
        gid = (n-1)*NDPN + loc + 1;
        if n==1 || n==N_NODE
            dof2free(gid) = -1;
        else
            dof2free(gid) = k-1; k = k+1;
        end
    end
end

% 刚度/质量
Kf        = zeros(N_FREE, N_FREE);
Mf_struct = zeros(N_FREE, N_FREE);
Mf_add    = zeros(N_FREE, N_FREE);

for e = 1:N_ELE
    Le = BIN_SIZE;
    kv = [12     6*Le  -12    6*Le;
          6*Le   4*Le^2 -6*Le 2*Le^2;
         -12    -6*Le   12    -6*Le;
          6*Le   2*Le^2 -6*Le 4*Le^2];
    kw = kv;

    Ke = zeros(8,8);
    for i = 1:4
        for j = 1:4
            Ke(vidx(i),vidx(j)) = kv(i,j)*E_MOD*Iz/Le^3; % v
            Ke(widx(i),widx(j)) = kw(i,j)*E_MOD*Iy/Le^3; % w
        end
    end

    Mbase = [156    22*Le   54    -13*Le;
             22*Le  4*Le^2 13*Le -3*Le^2;
             54     13*Le   156   -22*Le;
            -13*Le -3*Le^2 -22*Le 4*Le^2];
    Me = zeros(8,8);
    for i = 1:4
        for j = 1:4
            Me(vidx(i),vidx(j)) = Mbase(i,j)*RHO_STL*A*Le/420;
            Me(widx(i),widx(j)) = Mbase(i,j)*RHO_STL*A*Le/420;
        end
    end

    Me_add_loc = zeros(8,8);
    for i = 1:4
        for j = 1:4
            Me_add_loc(vidx(i),vidx(j)) = Mbase(i,j)*RHO_FLUID*A_DISP*Le/420;
            Me_add_loc(widx(i),widx(j)) = Mbase(i,j)*RHO_FLUID*A_DISP*Le/420;
        end
    end

    idx8 = ((e-1)*4+1):((e-1)*4+8);
    for i = 1:8
        fi = dof2free(idx8(i)); if fi<0, continue; end
        for j = 1:8
            fj = dof2free(idx8(j)); if fj<0, continue; end
            Kf(fi+1,fj+1)        = Kf(fi+1,fj+1)        + Ke(i,j);
            Mf_struct(fi+1,fj+1) = Mf_struct(fi+1,fj+1) + Me(i,j);
            Mf_add   (fi+1,fj+1) = Mf_add   (fi+1,fj+1) + Me_add_loc(i,j);
        end
    end
end

Mf = Mf_struct + Mf_add;

% FEM 特征与 Rayleigh 阻尼
[Vall,D2] = eig(Kf, Mf);
wn_all    = sqrt(real(diag(D2)));
[wn_all,ord] = sort(wn_all,'ascend');  Vall = Vall(:,ord);

zeta_target = 0.013;
w1 = wn_all(1);
w3 = wn_all(min(3,length(wn_all)));
alpha0 = 2*zeta_target*w1*w3/(w1+w3);
alpha1 = 2*zeta_target/(w1+w3);
Cf = alpha0*Mf + alpha1*Kf;

% 逐阶阻尼比（FEM）
c_modal = diag(Vall' * Cf * Vall);
xi_all  = c_modal ./ (2*wn_all);

% FEM 外载（段合力→均布→一致等效结点力）
Q_hist = zeros(N_FREE,nstep);
Le = BIN_SIZE;
for k = 1:nstep
    Q = zeros(N_FREE,1);
    for e = 1:N_ELE
        fy = Fy_bin(k,e) / Le;     % N/m
        fz = Fz_bin(k,e) / Le;     % N/m
        fe_w = fz * Le/2 * [1; Le/6; 1; -Le/6];
        fe_v = fy * Le/2 * [1; Le/6; 1; -Le/6];
        Qe = zeros(8,1);
        for i = 1:4
            Qe(widx(i)) = fe_w(i);
            Qe(vidx(i)) = fe_v(i);
        end
        idx8 = ((e-1)*4+1):((e-1)*4+8);
        for j = 1:8
            gid = dof2free(idx8(j)); if gid>=0, Q(gid+1) = Q(gid+1) + Qe(j); end
        end
    end
    Q_hist(:,k) = Q;
end

% FEM Newmark
[uu_FEM,~,~] = NewmarkBeta_MDOF(Mf, Cf, Kf, Q_hist, dt, nstep);
idv_mid = dof2free(MID_NODE*4 + 1);
idw_mid = dof2free(MID_NODE*4 + 2);
v_mid_FEM = uu_FEM(idv_mid+1,:);
w_mid_FEM = uu_FEM(idw_mid+1,:);

%% ================== -------- 第二部分：TMM (精确 expm) -------- ==================
% TMM 网格与参数
Nseg_TMM = BIN_COUNT;
lengths  = BIN_SIZE * ones(1,Nseg_TMM);
Earr     = E_MOD  * ones(1,Nseg_TMM);
marr     = m_line * ones(1,Nseg_TMM);
Iuse     = Iy;                % 两平面同值
x_nodes  = linspace(0,L_TOTAL,Nseg_TMM+1).';
x_mid    = L_TOTAL/2;

Still_Dimple = 0; Still_String = 0;  % 如需轴向力可设

% —— 扫频找固有（固支-固支）——
f_max_search = 1200;                           % Hz（按需要调）
w_scan = 0:5:(2*pi*f_max_search);              % 步长取 5 rad/s 更快些
yy = arrayfun(@(w) det_clamped(w,lengths,Earr,marr,Iuse,Still_Dimple,Still_String), w_scan);

wn_rad = [];
for i = 1:numel(w_scan)-1
    if yy(i)*yy(i+1) < 0
        zr = fzero(@(w) det_clamped(w,lengths,Earr,marr,Iuse,Still_Dimple,Still_String), ...
                   [w_scan(i), w_scan(i+1)]);
        if ~isempty(zr), wn_rad(end+1,1) = zr; end %#ok<SAGROW>
    end
end

K_MODE_TMM = min(80, numel(wn_rad));          % 取较多阶，保证带宽
% 模态形状（精确推进）
Zm = zeros(K_MODE_TMM, Nseg_TMM+1);
for n = 1:K_MODE_TMM
    Zm(n,:) = mode_shape_clamped(wn_rad(n), lengths,Earr,marr,Iuse,Still_Dimple,Still_String);
    Zm(n,:) = Zm(n,:) / max(abs(Zm(n,:)));
end
% 模态质量
Mn = zeros(K_MODE_TMM,1);
for n = 1:K_MODE_TMM
    phi = Zm(n,:).';
    acc = 0;
    for e = 1:Nseg_TMM
        Le = lengths(e);
        acc = acc + marr(e)*0.5*(phi(e)^2 + phi(e+1)^2)*Le;
    end
    Mn(n) = acc;
end
% 观测点&段均值
phi_mid = zeros(K_MODE_TMM,1);
phi_bar = zeros(K_MODE_TMM,Nseg_TMM);
for n = 1:K_MODE_TMM
    phi_mid(n) = interp1(x_nodes, Zm(n,:).', x_mid, 'linear','extrap');
    for e = 1:Nseg_TMM
        phi_bar(n,e) = 0.5*(Zm(n,e) + Zm(n,e+1));
    end
end

% —— 阻尼与 FEM 对齐（逐阶）——
% 用 FEM 的 xi_all 的前 K_MODE_TMM 阶
zeta_modal = xi_all(1:K_MODE_TMM);

% -------- TMM：w 平面（Fz 段合力 N）---------
Pg_w = zeros(K_MODE_TMM,nstep);
for k = 1:nstep
    Qn = phi_bar * Fz_bin(k,:).';     % N
    Pg_w(:,k) = Qn ./ Mn;             % m/s^2
end
[qq_w,~,~] = NewmarkBeta_modal_diag(wn_rad(1:K_MODE_TMM), zeta_modal, Pg_w, dt, nstep);
w_mid_TMM = (phi_mid.' * qq_w);

% -------- TMM：v 平面（Fy 段合力 N）---------
Pg_v = zeros(K_MODE_TMM,nstep);
for k = 1:nstep
    Qn = phi_bar * Fy_bin(k,:).';
    Pg_v(:,k) = Qn ./ Mn;
end
[qq_v,~,~] = NewmarkBeta_modal_diag(wn_rad(1:K_MODE_TMM), zeta_modal, Pg_v, dt, nstep);
v_mid_TMM = (phi_mid.' * qq_v);

%% ================== -------- 第三部分：对比 -------- ==================
figure('Name','Time Series: FEM vs TMM (midpoint)');
subplot(2,1,1);
plot(t,w_mid_FEM,'k-','LineWidth',1.0); hold on; grid on;
plot(t,w_mid_TMM,'r--','LineWidth',1.0);
xlabel('Time [s]'); ylabel('w [m]'); title('Midpoint w(t): FEM vs TMM'); legend('FEM','TMM');
subplot(2,1,2);
plot(t,v_mid_FEM,'k-','LineWidth',1.0); hold on; grid on;
plot(t,v_mid_TMM,'r--','LineWidth',1.0);
xlabel('Time [s]'); ylabel('v [m]'); title('Midpoint v(t): FEM vs TMM'); legend('FEM','TMM');

fs = 1/dt;
[f_w, P1_w_FEM] = onesided_psd_fft(w_mid_FEM, fs); [~, P1_w_TMM] = onesided_psd_fft(w_mid_TMM, fs);
[f_v, P1_v_FEM] = onesided_psd_fft(v_mid_FEM, fs); [~, P1_v_TMM] = onesided_psd_fft(v_mid_TMM, fs);

figure('Name','PSD: FEM vs TMM (midpoint)');
subplot(2,1,1);
loglog(f_w,P1_w_FEM,'k-', f_w,P1_w_TMM,'r--'); grid on; xlabel('Frequency [Hz]'); ylabel('PSD'); title('PSD of w'); legend('FEM','TMM','Location','southwest');
subplot(2,1,2);
loglog(f_v,P1_v_FEM,'k-', f_v,P1_v_TMM,'r--'); grid on; xlabel('Frequency [Hz]'); ylabel('PSD'); title('PSD of v'); legend('FEM','TMM','Location','southwest');

mask = (t>=t(1)) & (t<=t(end));
fprintf('RMS over [%g, %g]s:  w_FEM=%.6e, w_TMM=%.6e | v_FEM=%.6e, v_TMM=%.6e\n', ...
    t(1), t(end), rms(w_mid_FEM(mask)), rms(w_mid_TMM(mask)), rms(v_mid_FEM(mask)), rms(v_mid_TMM(mask)));

%% ================== —— 函数区 —— ==================

% ========== 段传递矩阵: 精确 expm ==========
function C = segC_exact(w, Le, E, m, I, Still_Dimple, Still_String)
    % 状态向量 Y = [y; theta; M; V]
    % Y' = A Y, A = [[0 1 0 0]; [0 0 1/(EI) 0]; [0 0 0 1]; [(m*w^2-N) 0 0 0]]
    Nax = Still_String - 2*Still_Dimple; % 与你之前记号保持
    A = [0, 1,          0,           0;
         0, 0,      1/(E*I),        0;
         0, 0,          0,           1;
         (m*w^2 - Nax), 0, 0,        0];
    C = expm(A * Le);
end

% ========== TMM：固支-固支 判零（右端 y=0, theta=0） ==========
function det_val = det_clamped(w, lengths, E, m, I, Still_Dimple, Still_String)
    T = eye(4);
    for i = 1:numel(lengths)
        Ci = segC_exact(w, lengths(i), E(i), m(i), I, Still_Dimple, Still_String);
        T = Ci * T;
    end
    % 左端施加 y(0)=theta(0)=0 -> 选基解 Z1=[0;0;1;0], Z2=[0;0;0;1]
    X1 = T * [0;0;1;0];
    X2 = T * [0;0;0;1];
    % 右端 y(L)=0, theta(L)=0 -> 行列式=0
    det_val = X1(1)*X2(2) - X1(2)*X2(1);
end

% ========== TMM：固支-固支 模态形状（精确推进） ==========
function Z = mode_shape_clamped(w, lengths, E, m, I, Still_Dimple, Still_String)
    % 先求 T，再求满足 theta(L)=0 的组合
    T = eye(4);
    for i = 1:numel(lengths)
        Ci = segC_exact(w, lengths(i), E(i), m(i), I, Still_Dimple, Still_String);
        T = Ci * T;
    end
    X1 = T * [0;0;1;0];
    X2 = T * [0;0;0;1];
    a  = -X2(2)/X1(2);             % 令 θ(L)=0
    Y0 = [0;0;1;0]*a + [0;0;0;1];  % 左端初值线性组合

    Z = zeros(1, numel(lengths)+1);
    Y = Y0;
    Z(1) = Y(1);
    for i = 1:numel(lengths)
        Ci = segC_exact(w, lengths(i), E(i), m(i), I, Still_Dimple, Still_String);
        Y = Ci * Y;
        Z(i+1) = Y(1);
    end
end

% ========== Newmark（物理坐标） ==========
function [uu, vv, aa] = NewmarkBeta_MDOF(M, C, K, Q_hist, dt, nstep)
    beta  = 0.25; gamma = 0.5;
    NDOF  = size(M,1);
    uu = zeros(NDOF,nstep); vv = zeros(NDOF,nstep); aa = zeros(NDOF,nstep);
    a0=1/(beta*dt^2); a1=gamma/(beta*dt); a2=1/(beta*dt);
    a3=1/(2*beta)-1; a4=gamma/beta-1; a5=dt*(gamma/(2*beta)-1);
    a6=dt*(1-gamma); a7=dt*gamma;
    Keff = K + a0*M + a1*C;
    [L,U,P] = lu(Keff);
    for k = 1:nstep-1
        Qeff = Q_hist(:,k+1) + M*(a0*uu(:,k)+a2*vv(:,k)+a3*aa(:,k)) + C*(a1*uu(:,k)+a4*vv(:,k)+a5*aa(:,k));
        y = L\(P*Qeff); uu(:,k+1)=U\y;
        aa(:,k+1)=a0*(uu(:,k+1)-uu(:,k)) - a2*vv(:,k) - a3*aa(:,k);
        vv(:,k+1)=vv(:,k) + a6*aa(:,k) + a7*aa(:,k+1);
    end
end

% ========== Newmark（模态对角） ==========
function [qq, qd, qdd] = NewmarkBeta_modal_diag(wn, zeta, Pg_hist, dt, nstep)
    beta=0.25; gamma=0.5; wn=wn(:); zeta=zeta(:);
    Kd=wn.^2; Cd=2*zeta.*wn; K_eff = Kd + 1/(beta*dt^2) + (gamma/(beta*dt))*Cd;
    K_eff_inv = 1./K_eff;
    K=numel(wn); qq=zeros(K,nstep); qd=qq; qdd=qq;
    a0=1/(beta*dt^2); a1=gamma/(beta*dt); a2=1/(beta*dt);
    a3=1/(2*beta)-1; a4=gamma/beta-1; a5=dt*(gamma/(2*beta)-1);
    a6=dt*(1-gamma); a7=dt*gamma;
    for k=1:nstep-1
        Qeff = Pg_hist(:,k+1) + (a0*qq(:,k)+a2*qd(:,k)+a3*qdd(:,k)) + Cd.*(a1*qq(:,k)+a4*qd(:,k)+a5*qdd(:,k));
        qq(:,k+1)  = K_eff_inv .* Qeff;
        qdd(:,k+1) = a0*(qq(:,k+1)-qq(:,k)) - a2*qd(:,k) - a3*qdd(:,k);
        qd(:,k+1)  = qd(:,k) + a6*qdd(:,k) + a7*qdd(:,k+1);
    end
end

% ========== 单边 PSD ==========
function [f, P1] = onesided_psd_fft(sig, fs)
    N = length(sig); Y = fft(sig); P2 = (abs(Y)/N).^2;
    P1 = P2(1:floor(N/2)+1); if numel(P1)>2, P1(2:end-1)=2*P1(2:end-1); end
    f = fs*(0:floor(N/2))/N;
end

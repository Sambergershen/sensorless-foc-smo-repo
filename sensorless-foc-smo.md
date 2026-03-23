# 无感 FOC 控制 —— 基于滑模观测器（SMO）—— 量产级方案

> 核心思路：用 SMO 从测量的电流和电压中重构反电动势，进而估计转子角度和速度，省去编码器/霍尔传感器。
> 
> 本文从数学推导到工程实现，覆盖完整链路：**i误差 → sign → z → 滤波 → ê → PLL → θ/ω**。

---

## 1. PMSM 数学模型

### 1.1 αβ 坐标系下的电压方程

三相 PMSM 经 Clarke 变换到静止两相 αβ 坐标系：

$$
\begin{aligned}
v_\alpha &= R i_\alpha + L \frac{di_\alpha}{dt} + e_\alpha \\
v_\beta &= R i_\beta + L \frac{di_\beta}{dt} + e_\beta
\end{aligned}
$$

其中：
- $v_\alpha, v_\beta$：定子电压
- $i_\alpha, i_\beta$：定子电流（**可测**）
- $R$：定子电阻
- $L = L_s$：定子电感（表贴式 PMSM，$L_d = L_q = L_s$）
- $e_\alpha, e_\beta$：反电动势（**未知，需要观测**）

### 1.2 反电动势与转子角度的关系

$$
\begin{aligned}
e_\alpha &= -E \sin\theta_e = -\psi_f \omega_e \sin\theta_e \\
e_\beta &=  E \cos\theta_e =  \psi_f \omega_e \cos\theta_e
\end{aligned}
$$

其中 $\psi_f$ 为永磁体磁链，$\omega_e$ 为电角速度，$\theta_e$ 为电角度。

> **这就是整个无感 FOC 的目标：估计出 $e_\alpha, e_\beta$，然后 $\theta_e = \arctan2(-e_\alpha,\, e_\beta)$。**

---

## 2. 滑模观测器设计

### 2.1 状态方程

将电流方程写成状态空间形式：

$$
\frac{d}{dt}\begin{bmatrix} i_\alpha \\ i_\beta \end{bmatrix} = -\frac{R}{L}\begin{bmatrix} i_\alpha \\ i_\beta \end{bmatrix} + \frac{1}{L}\begin{bmatrix} v_\alpha - e_\alpha \\ v_\beta - e_\beta \end{bmatrix}
$$

### 2.2 构造滑模观测器

引入估计电流 $\hat{i}_\alpha, \hat{i}_\beta$，并加入滑模切换项 $z_\alpha, z_\beta$：

$$
\frac{d}{dt}\begin{bmatrix} \hat{i}_\alpha \\ \hat{i}_\beta \end{bmatrix} = -\frac{R}{L}\begin{bmatrix} \hat{i}_\alpha \\ \hat{i}_\beta \end{bmatrix} + \frac{1}{L}\begin{bmatrix} v_\alpha - \hat{e}_\alpha \\ v_\beta - \hat{e}_\beta \end{bmatrix} - \frac{1}{L}\begin{bmatrix} z_\alpha \\ z_\beta \end{bmatrix}
$$

滑模切换函数（sign 函数）：

$$
z_k = k_{smo} \cdot \text{sign}(\hat{i}_k - i_k), \quad k \in \{\alpha, \beta\}
$$

### 2.3 推导：为什么 $z$ 包含反电动势信息？

定义估计误差 $\tilde{i}_k = \hat{i}_k - i_k$，用观测器方程减去真实方程：

$$
\frac{d\tilde{i}_k}{dt} = -\frac{R}{L}\tilde{i}_k + \frac{1}{L}(e_k - \hat{e}_k) - \frac{1}{L}z_k
$$

**滑模面**定义为 $S = \{\tilde{i}_\alpha = 0,\; \tilde{i}_\beta = 0\}$。

进入滑模面后，误差被"锁定"在零上（Filippov 等效控制原理），所以 $d\tilde{i}/dt = 0$：

$$
0 = \frac{1}{L}(e_k - \hat{e}_k) - \frac{1}{L}z_k
$$

如果令 $\hat{e}_k = 0$（先不补偿），则：

$$
z_k = e_k
$$

> ⚠️ **严格性说明：** 该等效成立依赖于高频切换与理想滑模条件（切换频率 → ∞）。实际中由于 PWM 延迟、离散采样等非理想因素，等式严格应为：
> $$z_k = e_k + \Delta_k$$
> 其中 $\Delta_k$ 为非理想误差项（详见 5.4 节）。但在平均意义（等效控制）下，$z$ 仍包含 $e$ 的主要信息，通过后续滤波可提取。

---

## 3. 反电动势提取与角度计算

### 3.1 低通滤波器（经典方案，有局限性）

$$
\hat{e}_k = \frac{1}{\tau s + 1} z_k
$$

离散形式（一阶后向欧拉）：

$$
\hat{e}_k[n] = \frac{\tau}{\tau + T_s} \hat{e}_k[n-1] + \frac{T_s}{\tau + T_s} z_k[n]
$$

**LPF 的两个致命问题：**

1. **相位滞后：** $\theta_{delay} = \arctan(\omega_e \tau)$，速度越高延迟越大
2. **幅值衰减：** $|G(j\omega)| = \frac{1}{\sqrt{1 + (\omega\tau)^2}}$

> ⚠️ **幅值衰减对 PLL 的影响常被误解：**
> 
> PLL 等效增益 $\propto |\hat{e}|$。高速时 $\hat{e}$ 被 LPF 压小 → **PLL 等效带宽下降**（不是上升！）。
> 
> 这意味着高速段 PLL 跟踪变慢，不是变快。直觉上认为"高速更不稳定"是错的——实际是"高速更迟钝"。

### 3.2 角度计算

$$
\hat{\theta}_e = \arctan2(-\hat{e}_\alpha,\; \hat{e}_\beta)
$$

> ⚠️ **工程建议：不要直接用 arctan2。** 原因：噪声敏感、不连续（$\pm\pi$ 跳变）、MCU 上计算慢。推荐统一用 PLL 输出角度（见 4.2 节）。

---

## 4. 改进型 SMO：工业级优化

### 4.1 反电动势反馈闭环

基础 SMO 假设 $\hat{e}=0$，把估计出的 $\hat{e}$ 反馈回观测器，形成闭环，减小切换信号负担：

$$
\frac{d}{dt}\begin{bmatrix} \hat{i}_\alpha \\ \hat{i}_\beta \end{bmatrix} = -\frac{R}{L}\begin{bmatrix} \hat{i}_\alpha \\ \hat{i}_\beta \end{bmatrix} + \frac{1}{L}\begin{bmatrix} v_\alpha - \hat{e}_\alpha \\ v_\beta - \hat{e}_\beta \end{bmatrix} - \frac{1}{L}\begin{bmatrix} z_\alpha \\ z_\beta \end{bmatrix}
$$

### 4.2 PLL 锁相环（替代 arctan2）

$$
\begin{aligned}
\varepsilon &= \hat{e}_\alpha \cos\hat{\theta} + \hat{e}_\beta \sin\hat{\theta} \\
\dot{\hat{\omega}}_e &= K_p \varepsilon + K_i \int \varepsilon \, dt \\
\dot{\hat{\theta}} &= \hat{\omega}_e
\end{aligned}
$$

> ⚠️ **PLL 误差必须构造为正交形式（sin 型），这是核心结构要求。**
> 
> 代入 PMSM 反电动势模型验证：
> $$\varepsilon = (-E\sin\theta)\cos\hat{\theta} + (E\cos\theta)\sin\hat{\theta} = E\sin(\hat{\theta} - \theta)$$
> 
> 该形式在小角度下近似线性（$\sin x \approx x$），且唯一稳定点为 $\hat{\theta} = \theta$。
> 
> **如果写成 $\varepsilon = \hat{e}_\beta\cos\hat{\theta} - \hat{e}_\alpha\sin\hat{\theta}$（cos 型），代入可得 $\varepsilon = E\cos(\hat{\theta}-\theta)$，稳定点在 $\hat{\theta} = \theta \pm 90°$——PLL 会锁在错误相位。** 这是根本性的结构错误，不是参数问题。

PLL 的优势：
- 输出平滑的速度估计
- 天然带滤波效果
- 可调 PI 参数控制带宽

### 4.3 ⚡ PLL 输入归一化（关键优化）

原始 PLL 输入 $\varepsilon$ 的幅值随速度变化 → 高速时 PLL 增益"变大" → 容易不稳定。

**归一化：**

$$
\begin{aligned}
|\hat{e}| &= \sqrt{\hat{e}_\alpha^2 + \hat{e}_\beta^2} \\
\varepsilon &= \frac{\hat{e}_\alpha \cos\hat{\theta} + \hat{e}_\beta \sin\hat{\theta}}{|\hat{e}|}
\end{aligned}
$$

效果：PLL 增益不随速度变化，高速不发飘。

> ⚠️ **归一化的低速陷阱：**
> 
> 低速时 $|\hat{e}|$ 很小 → $\varepsilon \approx \text{噪声} / \text{小数}$ → 噪声被放大 → PLL 乱跳。比不归一化更差。
> 
> **正确做法——设置反电动势幅值下限 + 积分项冻结：**
> ```c
> float e_mag = sqrtf(ehat_a * ehat_a + ehat_b * ehat_b);
> 
> if (e_mag < smo->E_MIN) {
>     pll_active = 0;  // 冻结 PLL
>     smo->integral_eps *= 0.99f;  // 积分项缓慢衰减，防止偏置累积
> } else {
>     pll_active = 1;
> }
> 
> if (pll_active) {
>     eps = (ehat_a * cosf(theta) + ehat_b * sinf(theta)) / e_mag;
>     integral_eps += Ts * eps;  // 只在激活时积分
> }
> ```
> 
> **关键：** 冻结时不只停 $\varepsilon$，还要处理积分项。如果只设 $\varepsilon=0$ 但不管 `integral_eps`，恢复时 PLL 会"弹一下"（积分偏置释放）。

---

## 5. 工程优化技巧

> 决定效果的不是公式，而是：**滑模层是否锁住、滤波是否不过滤掉有用信息、PLL 是否既稳又不慢**——三者的动态匹配。

### 5.1 用饱和函数代替 sign

```c
// 饱和函数：边界层内线性，边界层外饱和
// phi = 边界层宽度，即线性区的范围
static inline float sat(float x, float phi) {
    if (x > phi) return phi;
    if (x < -phi) return -phi;
    return x;
}

// 使用方式（phi 直接就是边界层宽度，一目了然）
float z_a = K * sat(err_a, smo->phi) / smo->phi;
float z_b = K * sat(err_b, smo->phi) / smo->phi;
```

与 sign/tanh 对比：

| 函数 | 抖振 | 计算量 | 可控性 |
|------|------|--------|--------|
| sign | 最大 | 最低 | 差 |
| tanh | 较小 | 较高（浮点除+查表） | 中 |
| **sat** | 可控（由 $\phi$ 决定） | 最低（比较+限幅） | **最好** |

### 5.2 动态 K_smo（非常关键 🔥）

$e \propto \omega$，固定 $K_{smo}$ 在全速域不是最优的：

```c
// 方案 1：带偏置
smo->K_smo = K0 + K1 * fabsf(smo->omega);

// 方案 2：电流自适应
smo->K_smo = K0 + K1 * fabsf(smo->omega) + K2 * i_mag;

// 方案 3：调制度自适应（推荐，防高调制度失真）
float v_mag = sqrtf(v_a * v_a + v_b * v_b);
float modulation = v_mag / Vdc;
smo->K_smo = K0 + K1 * fabsf(smo->omega) + K2 * i_mag + K3 * modulation;
```

**各分量作用：**

| 项 | 作用 | 场景 |
|----|------|------|
| $K_0$ | 基础保底 | 零速附近 |
| $K_1|\omega|$ | 随速度增强 | 反电动势增大时 |
| $K_2|i|$ | 随负载增强 | 电流增大→误差增大 |
| $K_3 \cdot m$ | 随调制度增强 | **高调制度/弱磁区防失真** |

> ⚠️ 接近电压饱和区（调制度 >0.9）时，逆变器非线性急剧恶化，$z$ 严重失真。$K_3$ 项在此区间提供额外增益补偿。

### 5.3 积分型反电动势提取（替代 LPF）⚡

工业常见做法，用观测器替代 LPF：

$$
\frac{d\hat{e}_k}{dt} = k_{int} (z_k - \hat{e}_k)
$$

传递函数：

$$
\hat{e}(s) = \frac{k_{int}}{s + k_{int}} \cdot z(s)
$$

> ⚠️ **注意：** 积分型提取器**本质仍是一阶低通**，仍然有带宽限制和相位滞后。它的优势不是"无延迟"，而是与观测器结构一致、相位特性更优、幅值不衰减。不要被"替代 LPF"误导为完全无延迟。

离散：

```c
float k_int = 1.0f / TAU_INT;  // 等效带宽（rad/s）
smo->ehat_a += smo->Ts * k_int * (z_a - smo->ehat_a);
smo->ehat_b += smo->Ts * k_int * (z_b - smo->ehat_b);
```

与 LPF 对比：

| 特性 | LPF | 积分型 |
|------|-----|--------|
| 相位延迟 | 有（$\arctan(\omega\tau)$） | 更小（同带宽下） |
| 幅值衰减 | 有（高速被压） | 闭环结构下衰减更小，但带宽仍受 $k_{int}$ 限制 |
| 与观测器一致性 | 差（独立环节） | 好（同为积分器） |
| 本质 | 一阶低通 | 一阶低通（带宽由 $k_{int}$ 决定） |

> ⚠️ "幅值不衰减"容易误导。准确说法：积分型提取器在闭环结构下，幅值不像独立 LPF 那样被额外压缩。但 $k_{int}$ 仍决定带宽——选太小照样信号丢失、噪声残留。

### 5.4 z ≠ e：工程现实

推导中 $z = e$ 是理想情况。工程实际是：

$$
z = e + \Delta
$$

误差 $\Delta$ 来源：

| 来源 | 影响程度 | 解决方法 |
|------|----------|----------|
| **PWM 延迟** | 高（1~1.5 个控制周期） | 电压延迟对齐（见 5.7） |
| **死区时间** | 高（低占空比时致命） | 死区补偿 |
| **ADC 采样不同步** | 中 | PWM 中心对齐采样 |
| **R/L 参数误差** | 中 | 在线辨识 / 温度补偿 |
| **逆变器非线性** | 低~中 | 电压重构 |

> **必须做死区补偿和电压重构**，否则 $\hat{e}$ 被"污染"，整个链路都是错的。

### 5.5 电流观测器抗积分漂移

观测器中 $\hat{i}$ 由纯积分更新，长时间运行会因 ADC offset 等因素漂移。

**治标：加弱反馈修正**

$$
\hat{i}_k \mathrel{+}= T_s \cdot (\dots) - K_{corr} \cdot T_s \cdot (\hat{i}_k - i_{k,meas})
$$

```c
float k_corr = 50.0f;  // 远小于 R/L
smo->ihat_a -= smo->Ts * k_corr * (smo->ihat_a - i_a);
smo->ihat_b -= smo->Ts * k_corr * (smo->ihat_b - i_b);
```

**治本：ADC offset 在线消除**

```c
// 上电或空闲时采样（PWM 关断，相电流 = 0）
// 此时 ADC 读数即为 offset
// 运行中定期校准（如每 N 个周期取一次零电流窗口）
void ADC_CalibrateOffset(void) {
    float sum_a = 0, sum_b = 0;
    for (int i = 0; i < N_SAMPLES; i++) {
        sum_a += ADC_ReadPhaseA();
        sum_b += ADC_ReadPhaseB();
    }
    adc_offset_a = sum_a / N_SAMPLES;
    adc_offset_b = sum_b / N_SAMPLES;
}

// 运行中：
i_a_raw = ADC_ReadPhaseA() - adc_offset_a;  // 先消偏置
```

> ⚠️ 只做 $K_{corr}$ 是"止血"，消 ADC offset 才是"治本"。两者都做才完整。

### 5.6 速度输出滤波

PLL 输出的 $\hat{\omega}$ 包含纹波，直接送速度环会导致电流抖动。

```c
// 只滤波速度，不滤波角度！
float alpha_omega = smo->Ts / (TAU_OMEGA + smo->Ts);
smo->omega_filt = alpha_omega * smo->omega
                + (1.0f - alpha_omega) * smo->omega_filt;
// 送速度环用 omega_filt
// 送角度积分用 omega（原始值，保持动态响应）
```

> ⚠️ **原则：θ 不滤，只滤 ω。** 滤 θ 会导致相位延迟直接叠加到控制上。

### 5.7 ⚡ 电压延迟对齐（很多人调不稳的真正原因）

实际系统中电压和电流存在天然的 1 拍延迟：

$$
v(k-1) \xrightarrow{\text{1 个 } T_s} i(k)
$$

如果 SMO 同时用 $v(k)$ 和 $i(k)$，就存在相位错位。

**方案 A：用上一拍电压（推荐，最简单）**

```c
// 在 SMO_Update 中：
float v_a_used = smo->v_a_prev;
float v_b_used = smo->v_b_prev;

// 保存当前电压供下周期用
smo->v_a_prev = v_a;
smo->v_b_prev = v_b;

// 用 v_a_used, v_b_used 进行观测器更新
```

**方案 B：电流预测补偿（更精确）**

```c
// 用当前电压预测当前电流（1 步前向欧拉）
float i_pred_a = i_a_prev + Ts * L_inv * (v_a_prev - R * i_a_prev - ehat_a_prev);
float i_pred_b = i_b_prev + Ts * L_inv * (v_b_prev - R * i_b_prev - ehat_b_prev);

// 用预测电流代替实测电流计算误差
float err_a = smo->ihat_a - i_pred_a;
float err_b = smo->ihat_b - i_pred_b;
```

> ⚠️ 这是实际工程中 SMO "调了半天角度总是偏"的一个常见原因——不是参数问题，是时序问题。

### 5.8 ⚡ ê 限幅 + PLL anti-windup

**ê 限幅：防止异常时 PLL 被拉飞**

```c
float E_MAX = 1.5f * psi_f * omega_rated;  // 反电动势物理上限
smo->ehat_a = clampf(smo->ehat_a, -E_MAX, E_MAX);
smo->ehat_b = clampf(smo->ehat_b, -E_MAX, E_MAX);
```

**PLL anti-windup：速度限幅时停止积分**

```c
float omega_raw = smo->Kp_pll * eps + smo->Ki_pll * smo->integral_eps;
float omega_clamped = clampf(omega_raw, -smo->omega_max, smo->omega_max);

// anti-windup：如果限幅生效，不累积积分
if (fabsf(omega_raw) > smo->omega_max) {
    // 积分已经够了，不再累加
    smo->integral_eps -= smo->Ts * eps;  // 回退本次积分
}
smo->omega = omega_clamped;
```

---

## 6. 离散化实现（适合 MCU/DSP）

### 6.1 完整代码框架（量产级）

```c
#include <math.h>

#ifndef PI
#define PI 3.14159265358979f
#endif

static inline float clampf(float x, float lo, float hi) {
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

static inline float sat(float x, float phi) {
    if (x > phi) return phi;
    if (x < -phi) return -phi;
    return x;
}

typedef struct {
    // 电机参数
    float R, L;
    float Vdc;             // 母线电压
    float psi_f;           // 永磁体磁链
    float omega_rated;     // 额定电角速度
    
    // 滑模
    float K_smo_k0, K_smo_k1, K_smo_k2, K_smo_k3;
    float phi;             // 饱和函数边界层
    
    // 反电动势提取
    float k_int;           // 积分型提取器带宽（1/τ）
    float E_MIN;           // 反电动势最小阈值（低于此冻结 PLL）
    float E_MAX;           // 反电动势最大限幅
    
    // PLL
    float Kp_pll, Ki_pll;
    float omega_max;       // 速度限幅
    float tau_omega;       // 速度滤波时间常数
    
    // 修正
    float k_corr;          // 电流观测器抗漂移增益
    
    // 电压延迟对齐
    float v_a_prev, v_b_prev;
    
    // ADC offset
    float adc_offset_a, adc_offset_b;
    
    // 状态
    float ihat_a, ihat_b;
    float ehat_a, ehat_b;
    float theta;           // 估计角度（rad）
    float omega;           // 估计角速度（rad/s）
    float omega_filt;      // 滤波后角速度（送速度环）
    float integral_eps;    // PLL 积分项
    int pll_active;        // PLL 激活标志
    
    float Ts;              // 控制周期
} SMO_Observer_t;

void SMO_Init(SMO_Observer_t *smo, float Ts) {
    smo->Ts = Ts;
    smo->ihat_a = smo->ihat_b = 0.0f;
    smo->ehat_a = smo->ehat_b = 0.0f;
    smo->theta = 0.0f;
    smo->omega = 0.0f;
    smo->omega_filt = 0.0f;
    smo->integral_eps = 0.0f;
    smo->pll_active = 0;
    smo->v_a_prev = smo->v_b_prev = 0.0f;
    // 以下参数需根据电机设定
}

void SMO_Update(SMO_Observer_t *smo,
                float v_a, float v_b,
                float i_a_raw, float i_b_raw)
{
    // ========== 0. ADC offset 消除 ==========
    float i_a = i_a_raw - smo->adc_offset_a;
    float i_b = i_b_raw - smo->adc_offset_b;

    // ========== 1. 电压延迟对齐（用上一拍电压）==========
    float v_a_used = smo->v_a_prev;
    float v_b_used = smo->v_b_prev;
    smo->v_a_prev = v_a;
    smo->v_b_prev = v_b;

    // ========== 2. 电流误差 ==========
    float err_a = smo->ihat_a - i_a;
    float err_b = smo->ihat_b - i_b;

    // ========== 3. 动态滑模增益 ==========
    float i_mag = sqrtf(i_a * i_a + i_b * i_b);
    float v_mag = sqrtf(v_a_used * v_a_used + v_b_used * v_b_used);
    float modulation = v_mag / smo->Vdc;
    float K = smo->K_smo_k0
            + smo->K_smo_k1 * fabsf(smo->omega)
            + smo->K_smo_k2 * i_mag
            + smo->K_smo_k3 * modulation;

    // ========== 4. 滑模切换（饱和函数）==========
    float z_a = K * sat(err_a, smo->phi) / smo->phi;
    float z_b = K * sat(err_b, smo->phi) / smo->phi;

    // ========== 5. 反电动势提取（积分型）==========
    smo->ehat_a += smo->Ts * smo->k_int * (z_a - smo->ehat_a);
    smo->ehat_b += smo->Ts * smo->k_int * (z_b - smo->ehat_b);

    // ========== 6. ê 限幅 ==========
    smo->ehat_a = clampf(smo->ehat_a, -smo->E_MAX, smo->E_MAX);
    smo->ehat_b = clampf(smo->ehat_b, -smo->E_MAX, smo->E_MAX);

    // ========== 7. 电流观测器更新 ==========
    float L_inv = 1.0f / smo->L;
    smo->ihat_a += smo->Ts * L_inv * (v_a_used - smo->R * smo->ihat_a
                                       - smo->ehat_a - z_a);
    smo->ihat_b += smo->Ts * L_inv * (v_b_used - smo->R * smo->ihat_b
                                       - smo->ehat_b - z_b);

    // ========== 8. 抗积分漂移 ==========
    smo->ihat_a -= smo->Ts * smo->k_corr * (smo->ihat_a - i_a);
    smo->ihat_b -= smo->Ts * smo->k_corr * (smo->ihat_b - i_b);

    // ========== 9. PLL（归一化 + 低速冻结 + anti-windup）==========
    float e_mag = sqrtf(smo->ehat_a * smo->ehat_a + smo->ehat_b * smo->ehat_b);
    float eps = 0.0f;

    if (e_mag >= smo->E_MIN) {
        smo->pll_active = 1;
        eps = (smo->ehat_a * cosf(smo->theta)
             + smo->ehat_b * sinf(smo->theta)) / e_mag;
        smo->integral_eps += smo->Ts * eps;
    } else {
        smo->pll_active = 0;
        smo->integral_eps *= 0.99f;  // 缓慢衰减，防偏置累积
    }

    float omega_raw = smo->Kp_pll * eps + smo->Ki_pll * smo->integral_eps;

    // Anti-windup（标准 back-calculation）
    float integral_try = smo->integral_eps + smo->Ts * eps;
    float omega_try = smo->Kp_pll * eps + smo->Ki_pll * integral_try;
    
    // 只有不饱和才真正更新积分
    if (fabsf(omega_try) <= smo->omega_max) {
        smo->integral_eps = integral_try;
    } else {
        // 饱和时，不更新积分（等效回退）
        smo->integral_eps = smo->integral_eps;  // 保持原值
    }
    smo->omega = clampf(omega_try, -smo->omega_max, smo->omega_max);

    // ========== 10. 角度积分 ==========
    smo->theta += smo->Ts * smo->omega;

    // ========== 11. 角度 wrap（if，不用 while）==========
    if (smo->theta > PI)       smo->theta -= 2.0f * PI;
    else if (smo->theta < -PI) smo->theta += 2.0f * PI;

    // ========== 12. 速度滤波（只滤 ω，不滤 θ）==========
    float alpha_w = smo->Ts / (smo->tau_omega + smo->Ts);
    smo->omega_filt += alpha_w * (smo->omega - smo->omega_filt);
}
```

> **关于角度 wrap：** 使用 `if-else` 而非 `while`。在正常控制中每拍角度增量远小于 $\pi$（`Ts * ω_max << π`），`if-else` 足够；`while` 在高频 ISR 中有不确定执行时间，极端情况影响实时性。

### 6.2 电压获取

SMO 需要实际的 $v_\alpha, v_\beta$，不是参考值。获取方式：

| 方式 | 精度 | 成本 |
|------|------|------|
| **电阻分压 + ADC** | ⭐⭐⭐⭐⭐ | 需要硬件 |
| **占空比重构** | ⭐⭐⭐ | 免费 |
| **直接用参考电压** | ⭐⭐ | 免费但误差大 |

占空比重构公式（SVPWM）：

$$
v_\alpha = \frac{V_{dc}}{2} \cdot \left( T_a - \frac{T_a + T_b + T_c}{3} \right)
$$

考虑死区时间补偿效果更好。

---

## 7. 关键参数一览

| 参数 | 符号 | 作用 | 调节建议 |
|------|------|------|----------|
| **滑模增益** | $K_{smo}$ | 到达滑模面的速度和鲁棒性 | 推荐 $K_0 + K_1\|\omega\| + K_2\|i\| + K_3 m$ 动态形式 |
| **饱和边界层** | $\phi$ | 控制抖振与跟踪精度的折中 | 过大→滑模特性弱化，过小→接近 sign 抖振大。典型：电流纹波的 1~3 倍 |
| **提取带宽** | $k_{int} = 1/\tau$ | 反电动势提取速度 | 典型 200~1000 rad/s |
| **反电动势阈值** | $E_{min}$ | 低于此冻结 PLL | 防止低速噪声放大。典型：额定反电动势的 5~10% |
| **反电动势限幅** | $E_{max}$ | 防异常时 PLL 被拉飞 | 典型：$\psi_f \cdot \omega_{rated} \times 1.5$ |
| **PLL Kp** | $K_p$ | 角度跟踪带宽 | 影响动态响应，过大不稳定，过小跟踪慢 |
| **PLL Ki** | $K_i$ | 速度估计精度 | 消除稳态误差，配合 anti-windup |
| **速度限幅** | $\omega_{max}$ | 防止速度估计飞掉 | 设为额定转速的 1.5~2 倍 |
| **抗漂移增益** | $K_{corr}$ | 防止电流观测器长期漂移 | 远小于 $R/L$，典型 $R/L$ 的 1/10 |
| **速度滤波常数** | $\tau_\omega$ | 平滑速度输出 | 典型 5~20ms。只滤 ω 不滤 θ |
| **定子电阻 R** | $R$ | 模型匹配 | 温度漂移严重，需要在线辨识或温度补偿 |
| **定子电感 L** | $L$ | 观测器动态 | 相对稳定，但饱和区会变化 |

### 7.1 ⚡ 系统化参数设计（从频域推导，不是拍脑袋）

SMO + ê 提取 + PLL 构成**三环耦合动态系统**，参数之间强耦合。靠经验逐个调参，换电机就全崩。

本节把整个链路压扁为一个可控的二阶系统，从频域反推参数。

#### 7.1.1 等效模型推导

**链路：** $z \xrightarrow{\text{ê提取}} \hat{e} \xrightarrow{\text{PLL}} \hat{\theta}$

**Step 1：SMO 本体**

滑模成立后 $z \approx e$（等效控制），SMO 本体近似**单位增益**。

**Step 2：PLL 误差函数（归一化后）**

锁定附近（这是设计前提），正交 PLL 的误差：

$$
\varepsilon \approx \hat{\theta} - \theta
$$

归一化后 PLL 输入已经是"角度误差"本身。

**Step 3：ê 提取器**

$$
\hat{e}(s) = \frac{k_{int}}{s + k_{int}} \cdot z(s)
$$

等效为一阶低通，带宽 $k_{int}$，相位延迟 $\approx -\arctan(\omega / k_{int})$。

**Step 4：PLL + 积分**

$$
\hat{\theta}(s) = \frac{1}{s} \left( K_p + \frac{K_i}{s} \right) \cdot \varepsilon(s)
$$

**完整开环传递函数：**

$$
G(s) = \underbrace{\frac{k_{int}}{s + k_{int}}}_{\text{ê 提取}} \cdot \underbrace{\left( K_p + \frac{K_i}{s} \right)}_{\text{PLL PI}} \cdot \underbrace{\frac{1}{s}}_{\omega \to \theta}
$$

#### 7.1.2 化为标准二阶系统

**第一步：忽略 ê 提取延迟**（假设 $k_{int} \gg \omega_n$，先设计 PLL）

$$
G(s) \approx \left( K_p + \frac{K_i}{s} \right) \cdot \frac{1}{s}
$$

闭环特征方程：

$$
s^2 + K_p s + K_i = 0
$$

对比标准二阶系统 $s^2 + 2\zeta\omega_n s + \omega_n^2 = 0$，得：

$$
\boxed{K_p = 2\zeta\omega_n}
$$

$$
\boxed{K_i = \omega_n^2}
$$

**第二步：把 ê 提取延迟加回来**

ê 提取引入额外相位 $\varphi = -\arctan(\omega / k_{int})$。

如果 $\omega_n \approx k_{int}$，相位损失 ≈ 45° → 系统直接变抖。

$$
\boxed{k_{int} \geq (3 \sim 5) \times \omega_n}
$$

> ⚠️ **工程铁律：** $k_{int}$ 不够大，PLL 再怎么调都稳不住。这不是 PLL 的问题，是前端信息带宽不够。

#### 7.1.3 完整设计流程（可直接落地）

```
Step 1: 定 PLL 带宽 ω_n
        ω_n = 2π × (20~100 Hz)
        推荐起步：ω_n = 2π × 50 ≈ 314 rad/s

Step 2: 定阻尼 ζ
        ζ = 0.7（黄金值，平衡响应速度和超调）

Step 3: 算 PLL 参数
        Kp = 2ζω_n = 2 × 0.7 × 314 ≈ 440
        Ki = ω_n² = 314² ≈ 98500

Step 4: 设计 ê 提取带宽
        k_int ≥ (3~5) × ω_n
        推荐：k_int = 1500 rad/s

Step 5: 验证关键比值
        ω_n / k_int ≤ 0.3  ← 不满足则必然抖动

Step 6: 速度环带宽
        ω_speed = 0.2 × ω_n ≈ 63 rad/s  // 1/5 比值是针对有编码器系统的经验值
        // 无感 FOC 中速度估计本身已有延迟，实际工程中通常取 ω_n 的 1/8 ~ 1/10 更稳妥
        // 建议保守起步用 1/8：ω_speed = 0.125 × ω_n ≈ 39 rad/s

Step 7: 速度滤波
        τ_ω ≈ 1 / (2π × ω_n) ≈ 3~5 ms
```

**耦合关系示意（为什么必须从内到外设计）：**

```
k_int ↑ → ê 带宽 ↑ → PLL 输入延迟 ↓（好）
         → ê 噪声 ↑  → PLL 抖动 ↑（坏）
         → 被迫降 Kp_pll 或加 τ_ω
         → PLL 带宽 ↓ → 速度环被迫也降
```

> ⚠️ 如果不按此规则，可能出现：提高 $k_{int}$ 试图减少延迟，结果噪声放大导致 PLL 不稳，再降 PLL 带宽又导致速度环振荡——**三环互相牵扯，永远调不稳**。

#### 7.1.4 一组"安全参数"（10kHz 控制周期，普通 PMSM）

```c
// ê 提取
float k_int = 1500.0f;       // 带宽 1500 rad/s ≈ 239 Hz

// PLL（从 ω_n=314, ζ=0.7 设计）
float Kp_pll = 400.0f;       // 2ζω_n ≈ 440，略保守
float Ki_pll = 90000.0f;     // ω_n² ≈ 98500，略保守

// 速度滤波
float tau_omega = 0.01f;     // 10ms

// 反电动势阈值
float E_MIN = 0.5f;          // 根据具体电机调整

// 验证：
// ω_n / k_int = 314 / 1500 = 0.21 < 0.3  ✅
// ω_speed = 0.2 × 314 = 63 rad/s  ✅
```

特点：不激进、不容易炸、基本一次能跑起来。

#### 7.1.5 进阶优化

**自适应 PLL 带宽：**

```c
float omega_n = OMEGA_N_BASE + K_ADAPT * fabsf(smo->omega);
float Kp = 2.0f * ZETA * omega_n;
float Ki = omega_n * omega_n;
```

高速时 PLL 更快（跟踪更紧），低速时更稳（抗噪声）。

**相位前馈补偿（补偿 ê 提取延迟）：**

```c
// 补偿提取器引入的相位延迟
float theta_comp = atanf(smo->omega / smo->k_int);
smo->theta_out = smo->theta + theta_comp;
```

高速时 $\theta_{comp}$ 显著（如 $\omega=1000, k_{int}=1500 \Rightarrow \theta_{comp} \approx 33.7°$），补偿后高速性能明显提升。

**PLL 误差限幅（防瞬态打爆）：**

```c
float eps_max = 0.5f;  // 归一化后最大误差
eps = clampf(eps, -eps_max, eps_max);
```

---

## 8. 调试步骤

### Step 1：观测器单独测试（开环角度）

在开环 V/f 或 I/f 控制下运行 SMO，只观测不闭环：

1. 检查估计电流 $\hat{i}$ 是否跟踪实际电流 $i$
2. 用 DAC 或串口输出 $z_\alpha, z_\beta$，确认滑模已建立
3. 用 DAC 输出 $\hat{e}_\alpha, \hat{e}_\beta$，观察是否为正弦波
4. 用示波器对比估计角度与编码器角度（如果有）

**关键验证：画 ê 的李萨如图形（ê_α vs ê_β）**

| 图形 | 含义 |
|------|------|
| ✅ **圆** | 正常 |
| ❌ **椭圆** | 参数错误（L/R 不匹配） |
| ❌ **偏移** | 电压测量错误（死区/ADC偏置） |
| ❌ **扭曲/花瓣** | $K_{smo}$ / 提取带宽不合适 |
| ❌ **噪声团** | SNR 太低（转速太慢或采样有问题） |

### Step 2：低速启动

SMO 在极低速时信噪比差的本质：

$$
\text{信号} \propto \omega, \quad \text{噪声} \approx \text{常数}, \quad \text{SNR} \propto \omega
$$

当 $\omega \to 0$，SMO 变成"在噪声上做角度估计"。

1. 先用开环 I/f 启动到一定转速（如 10% 额定）
2. 切换到 SMO 闭环
3. 逐渐降低切换速度

### Step 3：闭环调试

1. 先低速（20% 额定）验证
2. 逐步提高转速
3. 加减载测试动态响应
4. 参数逐个微调：

```
调试顺序建议：
K_smo → φ → k_int → E_MIN → PLL_Kp → PLL_Ki → τ_ω
```

### Step 4：关键调试项

#### 速度环 PI 调参

SMO 估计的速度有纹波，速度环 PI 不能太激进，否则电机抖动。建议：

- 速度环带宽 ≤ SMO 观测器带宽的 1/5
- 使用 `omega_filt`（滤波后速度）送速度环

#### 死区补偿

逆变器死区时间会在低占空比时产生电压误差，直接影响 SMO 精度。**必须做死区补偿。**

### Step 5：常见问题排查

| 现象 | 可能原因 | 解决 |
|------|----------|------|
| 电机不转 / 抖动 | 角度估计偏差大 | 检查相序、校准零点角度 |
| 高速失控 | 相位补偿不足 | 减小 $\tau$ / 增大 $k_{int}$ |
| 低速抖动 | SNR 太低 | 提高 $E_{min}$ / 提高启动转速 / 用注入法 |
| 电流谐波大 | $K_{smo}$ 过大或 $\phi$ 太小 | 降低 $K_{smo}$ / 增大 $\phi$ |
| 启动失败 | 初始角度错误 | I/f 启动 + 无缝切换 |
| 温度变化后漂移 | $R$ 漂移 | 在线电阻辨识或温度补偿 |
| $\hat{e}$ 轨迹椭圆 | L/R 不匹配 | 重新测量电机参数 |
| $\hat{e}$ 轨迹偏移 | 电压测量误差 | 检查死区补偿 / ADC 偏置 |
| 速度突然飞掉 | PLL 积分饱和 | 检查 anti-windup / $\omega_{max}$ |
| 长时间运行漂移 | 观测器积分漂移 | 检查 $K_{corr}$ / ADC offset 校准 |
| PLL 低速乱跳 | 归一化噪声放大 | 提高 $E_{min}$ / 积分冻结 |
| 切换时角度跳变 | 积分偏置未清理 | 冻结时衰减 `integral_eps` |
| 角度总是偏一个固定值 | 电压延迟未对齐 | 使用上一拍电压（见 5.7） |
| 高调制度区失稳 | 逆变器非线性 | 增加 $K_3$ 项 / 增大 $K_{corr}$ |

---

## 9. 完整框图（量产级）

```
                              ┌─────────────────────┐
  v(k),i(k) ─── ADC offset ──▶│  电压延迟对齐 (v(k-1))│
                              └─────────┬───────────┘
                                        │
                              ┌─────────▼───────────┐
                              │     SMO 核心         │──▶ z_α, z_β
                              │  (sat + 动态 K)      │
                              └─────────┬───────────┘
                                        │
                              ┌─────────▼──────────┐
                              │ 积分型反电动势提取器  │──▶ ê_α, ê_β
                              │ ê(s) = k/(s+k)·z(s) │
                              └─────────┬──────────┘
                                        │
                                  [ê 限幅]
                                        │
                              ┌─────────▼────┐
                              │     PLL      │
                              │  归一化输入   │
                              │  低速冻结     │
                              │  anti-windup  │──▶ ω（原始）
                              │  ω 限幅       │
                              └───┬──────┬───┘
                                  │      │
                             ∫ → θ    ω → LPF → ω_filt
                             [θ wrap]  （送速度环）
                                 │
                                 ▼
                            θ̂（送 Park / 反Park）

  反馈回路：
  ê → SMO 核心（闭环）
  ω̂_e → 动态 K_smo（K0+K1|ω|+K2|i|+K3·m）
  i_meas → 抗漂移修正（K_corr）
```

---

## 10. SMO 性能边界

| 区域 | 表现 | 说明 |
|------|------|------|
| 0 ~ 5% 额定转速 | ❌ 基本不可用 | SNR 太低 |
| 5% ~ 15% | ⚠️ 勉强可用 | 需要精细调参 + PLL 冻结策略 |
| **15% ~ 100%** | **✅ 最优区** | **SMO 的主战场** |
| >100%（弱磁） | ⚠️ 需要补偿 | 反电动势非线性，$e \neq \psi_f \omega$ |

**结论：SMO ≠ 全速域方案。**

### 弱磁区补偿（>100% 额定转速）

弱磁时反电动势不再与 $\omega$ 线性关系，$e \neq \psi_f \omega$。工业做法：

1. **电压模型补偿：** 根据弱磁电流指令修正观测器中的 $e$ 模型
2. **降低 SMO 权重：** 弱磁区逐渐减小 $K_{smo}$，避免过激
3. **混合 EKF：** 弱磁区切换到 EKF，EKF 对非线性模型更鲁棒

---

## 11. 全速域产品级方案

### 11.1 方案 A（最常见，低成本）

```
零速/低速：I/f 启动 → 中高速切换到 SMO → 高速 SMO + 弱磁补偿
```

### 11.2 方案 B（高端）

```
零速/低速：高频注入 → 中高速切换到 SMO → 高速 SMO / EKF
```

### 11.3 ⚡ 观测器切换逻辑（量产必须）

切换不是简单的速度阈值判断，需要**角度 + 角速度双重一致性验证**：

```
切换条件：
1. |ω| > ω_switch_min                          // 速度高于下限
2. |Δθ| = |θ_smo - θ_other| < θ_tol             // 角度一致
3. |Δω| = |ω_smo - ω_other| < ω_tol             // 角速度一致（防方向错）
4. 一致性持续 T_confirm 时间                      // 非瞬时抖动
```

```c
typedef enum {
    OBS_MODE_OPENLOOP,
    OBS_MODE_SMO,
    OBS_MODE_BLEND
} ObsMode_t;

typedef struct {
    ObsMode_t mode;
    float blend_factor;
    float confirm_timer;
} ObsSwitch_t;

void Obs_SwitchLogic(ObsSwitch_t *sw, SMO_Observer_t *smo,
                     float theta_other, float omega_other,
                     float omega_switch_min, float theta_tol,
                     float omega_tol, float t_confirm, float t_blend)
{
    float delta_theta = smo->theta - theta_other;
    // 用 if 代替 while，避免不确定执行时间（见 6.1 节说明）
    if (delta_theta > PI)       delta_theta -= 2.0f * PI;
    else if (delta_theta < -PI) delta_theta += 2.0f * PI;
    float delta_omega = smo->theta - theta_other;

    int angle_ok   = fabsf(delta_theta) < theta_tol;
    int speed_ok   = fabsf(smo->omega) > omega_switch_min;
    int omega_ok   = fabsf(delta_omega) < omega_tol;

    switch (sw->mode) {
    case OBS_MODE_OPENLOOP:
        if (speed_ok && angle_ok && omega_ok) {
            sw->confirm_timer += smo->Ts;
            if (sw->confirm_timer >= t_confirm) {
                sw->mode = OBS_MODE_BLEND;
                sw->blend_factor = 0.0f;
                sw->confirm_timer = 0.0f;
            }
        } else {
            sw->confirm_timer = 0.0f;
        }
        break;

    case OBS_MODE_BLEND:
        sw->blend_factor += smo->Ts / t_blend;
        if (sw->blend_factor >= 1.0f) {
            sw->blend_factor = 1.0f;
            sw->mode = OBS_MODE_SMO;
        }
        break;

    case OBS_MODE_SMO:
        // 降级保护：SMO 异常时回退
        if (!angle_ok || fabsf(delta_omega) > omega_tol * 3.0f) {
            sw->mode = OBS_MODE_OPENLOOP;
            sw->blend_factor = 0.0f;
            sw->confirm_timer = 0.0f;
        }
        break;
    }

    // 最终角度 = 混合输出
    smo->theta_out = (1.0f - sw->blend_factor) * theta_other
                   + sw->blend_factor * smo->theta;
}
```

> **为什么加 Δω 检查？**
> 
> 角度一致但角速度不一致，意味着 PLL 可能锁在了错误频率上（比如锁在 2 倍频/半频）。这种情况角度短期看起来"对"，但方向和速度都错，很快就会失控。
> 
> 双重检查（Δθ + Δω）是量产安全网。

---

## 12. 与其他无感方案的对比

| 方案 | 低速 | 高速 | 计算量 | 适用场景 |
|------|------|------|--------|----------|
| **SMO** | ⭐⭐ | ⭐⭐⭐⭐ | 低 | 通用，成本低 |
| **高频注入** | ⭐⭐⭐⭐⭐ | ⭐ | 高 | 低速/零速 |
| **扩展卡尔曼 (EKF)** | ⭐⭐⭐ | ⭐⭐⭐⭐ | 高 | 全速域 |
| **SMO + 注入混合** | ⭐⭐⭐⭐⭐ | ⭐⭐⭐⭐⭐ | 中高 | 全速域最优 |

---

## 13. 从算法到产品：差距分析

当前方案已解决：

- ✅ 非线性观测（滑模 + 饱和函数 + 动态增益）
- ✅ 积分型提取（闭环结构，幅值不被额外压缩）
- ✅ 正交 PLL（sin 型误差，锁定 0°）+ 低速冻结 + anti-windup
- ✅ 电压延迟对齐
- ✅ 抗积分漂移 + ADC offset 消除
- ✅ 速度限幅 + 角度 wrap + 速度滤波
- ✅ ê 限幅
- ✅ 多观测器切换（Δθ + Δω 双重验证 + 渐变 + 降级回退）
- ✅ 参数带宽设计规则

**再往上一个档次的差距：**

| 维度 | 当前 | 产品级 |
|------|------|--------|
| **非理想因素建模** | 列举了来源 | 系统性建模 + 在线补偿 |
| **参数自整定** | 带宽规则 + 手动调参 | 上电自辨识（R/L/$\psi_f$） |
| **R 温漂** | 提到了问题 | 在线 R 估计（见 14 节） |
| **低速策略** | 冻结 + 硬切换 | 连续权重融合（见 15 节） |
| **故障处理** | 降级回退 | 分级保护（见 16 节） |
| **多电机适配** | 单电机 | 参数数据库 + 自动匹配 |
| **认证合规** | — | 功能安全（ISO 26262 / IEC 61800） |

---

## 14. ⚡ 在线 R 估计（温漂补偿）

### 14.1 为什么必须做

功率器件热起来后，定子电阻漂移 30% 是常态。$R$ 偏移导致：

$$
\hat{e} = z - R\hat{i} + R_{true} i \approx z + \Delta R \cdot i
$$

$\hat{e}$ 被 $\Delta R \cdot i$ 污染 → PLL "慢性中毒" → 角度缓慢偏移 → 电流坐标系错 → 误差自激放大。

### 14.2 实现方案

从稳态电压方程反推 $R$：

$$
R_{est} = \frac{v_\alpha - L \frac{di_\alpha}{dt} - \hat{e}_\alpha}{i_\alpha}
$$

离散化：

```c
void R_Estimate(SMO_Observer_t *smo, float v_a, float i_a, float di_a) {
    // di_a 用差分：di_a = (i_a - i_a_prev) / Ts
    if (fabsf(i_a) > I_MIN_FOR_REST) {  // 电流太小不估计
        float r_inst = (v_a - smo->L * di_a - smo->ehat_a) / i_a;
        // 只取正值（物理约束）
        if (r_inst > 0.0f && r_inst < 3.0f * smo->R) {
            // 一阶 LPF 平滑
            float alpha_r = smo->Ts / (TAU_R_EST + smo->Ts);
            smo->R += alpha_r * (r_inst - smo->R);
        }
    }
}
```

**要点：**
- 电流太小时不估计（避免除零/噪声放大）
- 结果做 LPF 平滑（$\tau_{R}$ 典型 1~5 秒）
- 加物理上下限（$R$ 不可能为负或暴增）
- 分别估计 α 和 β 轴取平均，或用两轴结果交叉验证

---

## 15. ⚡ 观测器连续权重融合（替代硬切换）

### 15.1 问题

11.3 节的切换逻辑是"硬切换"（渐变过渡也是有限区间）。问题：

- 切换点附近两个观测器可能输出矛盾
- 硬切换引入角度跳变风险
- 用户能感知到"顿挫"

### 15.2 连续权重融合

$$
\hat{\theta}_{out} = w \cdot \hat{\theta}_{SMO} + (1 - w) \cdot \hat{\theta}_{other}
$$

权重 $w$ 根据反电动势幅值连续变化：

$$
w = \text{sat}\left(\frac{|\hat{e}| - E_{blend,low}}{E_{blend,high} - E_{blend,low}},\; 1.0\right)
$$

```c
float smo_weight(float e_mag, float e_blend_low, float e_blend_high) {
    if (e_mag <= e_blend_low) return 0.0f;
    if (e_mag >= e_blend_high) return 1.0f;
    return (e_mag - e_blend_low) / (e_blend_high - e_blend_low);
}

// 使用
float w = smo_weight(e_mag, E_BLEND_LOW, E_BLEND_HIGH);
float theta_out = w * smo->theta + (1.0f - w) * theta_other;
float omega_out = w * smo->omega + (1.0f - w) * omega_other;
```

**参数建议：**
- $E_{blend,low}$：SMO 开始参与，典型 $E_{min} \times 1.5$
- $E_{blend,high}$：SMO 完全接管，典型 $E_{min} \times 3$

**优点：**
- 无缝过渡，无角度跳变
- 低速区域 SMO 自动"淡出"，不需要额外的切换逻辑
- 只依赖 $|\hat{e}|$ 一个判据，简单可靠

---

## 16. ⚡ 故障分级保护

### 16.1 问题

当前方案只有一级回退：异常 → OPENLOOP。太粗暴——轻微扰动也触发大动作。

### 16.2 三级故障处理

| 级别 | 触发条件 | 动作 | 影响 |
|------|----------|------|------|
| **Level 1** | PLL 速度突变 / ê 幅值异常 | 冻结 PLL 积分，保持当前 θ/ω | 用户无感 |
| **Level 2** | Δθ 超限 / 角度持续偏移 | 降低 SMO 权重，增大其他观测器权重 | 轻微性能下降 |
| **Level 3** | ê 崩溃 / 角度发散 / 速度飞掉 | 切换到 OPENLOOP | 可感知的降级 |

```c
typedef enum {
    FAULT_NONE = 0,
    FAULT_LEVEL1,  // PLL 冻结
    FAULT_LEVEL2,  // 降权
    FAULT_LEVEL3   // Openloop
} FaultLevel_t;

FaultLevel_t SMO_FaultCheck(SMO_Observer_t *smo,
                            float theta_other, float omega_other,
                            float theta_tol, float omega_tol)
{
    // Level 1: PLL 速度突变
    float omega_rate = fabsf(smo->omega - smo->omega_prev) / smo->Ts;
    if (omega_rate > OMEGA_RATE_MAX) {
        smo->pll_active = 0;
        return FAULT_LEVEL1;
    }

    // Level 1: ê 幅值异常
    float e_mag = sqrtf(smo->ehat_a * smo->ehat_a + smo->ehat_b * smo->ehat_b);
    if (e_mag > smo->E_MAX * 0.95f) {
        smo->pll_active = 0;
        return FAULT_LEVEL1;
    }

    // Level 2: 角度偏移持续超限
    float delta_theta = smo->theta - theta_other;
    while (delta_theta > PI)  delta_theta -= 2.0f * PI;
    while (delta_theta < -PI) delta_theta += 2.0f * PI;
    if (fabsf(delta_theta) > theta_tol * 2.0f) {
        smo->blend_factor *= 0.9f;  // 逐渐降权
        return FAULT_LEVEL2;
    }

    // Level 3: 角度发散
    if (fabsf(delta_theta) > theta_tol * 5.0f || fabsf(smo->omega) > smo->omega_max * 0.95f) {
        return FAULT_LEVEL3;
    }

    // 正常
    if (smo->pll_active == 0 && e_mag > smo->E_MIN) {
        smo->pll_active = 1;  // 自动恢复
    }
    return FAULT_NONE;
}
```

> **设计原则：** 能不动就不动，能小动不大动，能软切不硬切。用户体验上表现为"丝滑降级"而非"突然失控"。

---

## 17. SMO 的能力边界（最终结论）

> SMO 本质是**中高速观测器**，不是全速域方案。这句话不是贬低，是精确的能力定位。

| 策略 | 说明 |
|------|------|
| 低速靠 SMO | 折磨自己（SNR ∝ ω，物理限制） |
| 高速不用 SMO | 浪费性能（计算量低、鲁棒性好） |
| 全速域只靠 SMO | 不现实 |
| **中高速用 SMO + 低速用其他方法** | **正确做法** |

如果需要继续提升：

- **SMO + EKF 融合**：EKF 在全速域更鲁棒，但计算量大 10 倍
- **SMO → MRAS**：MRAS 在参数辨识方面更系统
- **全状态观测器（含磁链）**：更通用，但需要完整电机模型

---

## 参考资料

1. 韩国又石大学 Joong-Ho Song, "A New Approach to the Sliding Mode Observer-Based Sensorless Control for PMSM", 2011
2. Texas Instruments, "InstaSPIN-FOC™ and Sensorless-FOC (FAST™) Technical Reference Manual" (SPRUIK0)
3. STMicroelectronics, AN4091 "Sensorless PMSM Field Oriented Control"
4. 《永磁同步电机无位置传感器控制技术综述》，中国电机工程学报
5. V. Utkin, "Sliding Mode Control in Electromechanical Systems", Taylor & Francis, 1999

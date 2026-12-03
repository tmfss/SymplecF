# SymplecF 🌌

[![Fortran Package Manager](https://img.shields.io/badge/fpm-ready-green.svg)](https://fpm.fortran-lang.org/) [![License: GPL v2](https://img.shields.io/badge/License-GPL%20v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)

**SymplecF** is a Modern Fortran library of symplectic integrators for separable and non-separable Hamiltonian flows.

<div align="center">
  <figure>
    <figcaption><h3>Poincaré section for the double pendulum</h3></figcaption>
    <img src="https://assets.tmfss.net/chaosminicurse/figs/poincare_img.svg" alt="poincare_section" width="500"/>
  </figure>
</div>

> This repository was developed for a short course on *Introduction to Chaotic Systems* taught to undergraduate Physics students at the Universidade Federal de Viçosa (UFV). The [lecture notes](https://chaosminicurse.tmfss.net/) (in Portuguese) and the [course repository](https://github.com/tmfss/ChaoticSystems) are publicly available.

## Why Symplectic Integration?

Standard explicit ODE solvers (such as Runge–Kutta) do not preserve the geometric structure of Hamiltonian phase space, introducing spurious energy drift over long-time integrations of chaotic systems.

**SymplecF** implements structure-preserving integration schemes whose discrete flow maps satisfy the symplectic condition $M^T J M = J$, obeying Liouville's theorem and bounding energy errors to small, non-drifting oscillations around a modified (shadow) Hamiltonian.

---

## 📦 Installation

Add `SymplecF` as a dependency in your `fpm.toml`:

```toml
[dependencies]
SymplecF = { git = "https://github.com/tmfss/SymplecF.git" }
```

Build with release optimizations:

```bash
fpm build --profile release
```

---

## 🚀 Quick Start

Define the partial derivatives of your Hamiltonian ($\nabla_q H$ and $\nabla_p H$) as `pure` functions, bind them to a `system_t` object, and evolve the system with either `fr4_t` (separable) or `tao4_t` (non-separable):

```fortran
program main
    use symplecf_kinds_mod, only: dp
    use symplecf_mod, only: system_t, tao4_t
    implicit none

    type(system_t), target :: sys
    type(tao4_t)           :: integ
    integer :: step

    ! 1. Initialize state (q0, p0) and Hamiltonian gradients (dH/dq, dH/dp)
    call sys%new([0.5_dp, 0.0_dp], [0.0_dp, 0.0_dp], my_dqH, my_dpH)

    ! 2. Attach the 4th-order Tao integrator (dt = 0.05, coupling omega = 10.0)
    call integ%init(sys, step_size=0.05_dp, coupling_omega=10.0_dp)

    ! 3. Advance the system in time
    do step = 1, 1000
        call integ%step()
        ! Access current coordinates via sys%q and sys%p
    end do

    call sys%kill()

contains

    pure function my_dqH(q, p) result(dH)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dH(size(q))
        ! Return dH/dq (note: dp/dt = -dH/dq)
        dH = sin(q)
    end function my_dqH

    pure function my_dpH(q, p) result(dH)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dH(size(q))
        ! Return dH/dp (note: dq/dt = +dH/dp)
        dH = p
    end function my_dpH

end program main
```

---

## 🧮 Implemented Methods

### 1. Forest–Ruth 4th-Order Integrator (`fr4_t`)
Designed for **separable Hamiltonians** of the form $H(q,p) = T(p) + V(q)$.

The method composes three symmetric 2nd-order Position-Verlet (Strang splitting) sub-steps with fractional time steps:

$$\gamma = \frac{1}{2 - 2^{1/3}} \approx 1.351207$$

$$\Delta t_1 = \gamma\,\Delta t, \qquad \Delta t_2 = (1 - 2\gamma)\,\Delta t, \qquad \Delta t_3 = \gamma\,\Delta t$$

This forward–backward–forward sequence cancels the 3rd-order error terms in the Baker–Campbell–Hausdorff expansion, yielding 4th-order global accuracy while remaining strictly symplectic.

### 2. Molei Tao 4th-Order Extended Phase-Space Integrator (`tao4_t`)
Designed for **non-separable Hamiltonians** $H(q, p)$ (such as the double pendulum or coupled nonlinear systems), where standard explicit splitting cannot be applied directly.

Following Tao (2016), the phase space $(q, p) \in \mathbb{R}^{2d}$ is doubled with auxiliary ("phantom") variables $(X, Y) \in \mathbb{R}^{2d}$ under the extended Hamiltonian:

$$\bar{H}(q, p, X, Y) = H(q, Y) + H(X, p) + \frac{\omega}{2}\left(\|q - X\|^2 + \|p - Y\|^2\right)$$

where $\omega > 0$ (`coupling_omega`) penalizes numerical drift between the physical and phantom copies. $\bar{H}$ splits into three explicitly integrable flows (two Hamiltonian kicks/drifts and an exact harmonic rotation in $(q-X, p-Y)$), symmetrically composed into a 2nd-order map and promoted to 4th order via Forest–Ruth / Suzuki–Yoshida composition.

### 3. Exact Poincaré Sections via Hénon's Trick (`sys%poincare_crossing`)
When a trajectory crosses a Poincaré section hyperplane $q_k = q_{\text{sec}}$ between steps $(q_{\text{old}}, p_{\text{old}})$ and $(q, p)$, naive linear interpolation introduces noticeable phase-space distortion.

`system_t` provides `poincare_crossing(q_old, p_old, sec_idx, sec_val, q_cross, p_cross)`, implementing **Hénon's trick** (1982): the equations of motion are reparametrized using the section coordinate $q_k$ itself as the independent variable by dividing the Hamiltonian vector field by $\dot{q}_k = (\nabla_p H)_k$:

$$\frac{\mathrm{d}q}{\mathrm{d}q_k} = \frac{\nabla_p H}{\dot{q}_k}, \qquad \frac{\mathrm{d}p}{\mathrm{d}q_k} = -\frac{\nabla_q H}{\dot{q}_k}$$

A single 4th-order Runge–Kutta step of size $h = q_{\text{sec}} - q_{\text{old}, k}$ lands directly on $q_k = q_{\text{sec}}$ without perturbing the main symplectic trajectory.

```fortran
old_q = sys%q
old_p = sys%p
call integ%step()

if (old_q(1) < 0.0_dp .and. sys%q(1) >= 0.0_dp) then
    call sys%poincare_crossing(old_q, old_p, sec_idx=1, sec_val=0.0_dp, &
                               q_cross=q_cross, p_cross=p_cross)
end if
```

---

## 🏗️ Project Structure

```text
SymplecF/
├── src/
│   ├── symplecf_kinds.f90             # Precision kinds and clock_time timer
│   ├── system_interface.f90           # system_t class & Hénon Poincaré crossing
│   ├── symplecf.f90                   # Public facade module
│   └── integrators/
│       ├── abstract_integrator.f90    # Abstract integrator_t base class
│       ├── forestruth.f90             # fr4_t (separable Hamiltonians)
│       └── tao.f90                    # tao4_t (non-separable Hamiltonians)
├── test/                              # Simple & double pendulum benchmarks and plot_tests.py
└── fpm.toml
```

### Running Tests & Plots

Run the shell script `run_tests.sh`, or execute the steps explicitly:

```bash
fpm test --profile release
python test/plot_tests.py
```

---

## 📖 References

- Forest, E., & Ruth, R. D. (1990). *Fourth-order symplectic integration*. Physica D: Nonlinear Phenomena, 43(1), 105–117.
- Tao, M. (2016). *Explicit symplectic approximation of nonseparable Hamiltonians: Algorithm and long time performance*. Physical Review E, 94(4), 043303.
- Hénon, M. (1982). *On the numerical computation of Poincaré maps*. Physica D: Nonlinear Phenomena, 5(2–3), 412–414.
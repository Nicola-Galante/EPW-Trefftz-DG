# Trefftz discontinuous Galerkin methods using evanescent plane waves

<img src="ureal.png" width="300" align="right">

This repository contains the code accompanying [this paper]([link]).
It can be used to reproduce the numerical experiments,
which use evanescent plane waves to obtain stable and accurate
Trefftz-DG approximations of Helmholtz solutions, and the corresponding figures.

### Abstract

Solutions of the Helmholtz equation are well-approximated by superpositions of propagative
plane waves. However, such approximations are notoriously numerically unstable. Previous
works advocated instead the use of evanescent plane waves (defined using a complex-valued
direction vector) to obtain numerically stable approximations, but the construction of effective
discrete spaces is a difficult task.

We design a new family of discrete spaces, spanned by propagative and evanescent plane
waves, that are extremely simple to generate and use in numerical codes. When used in
conjunction with standard Trefftz discontinuous Galerkin formulations and simple oversampling
and elementwise regularization techniques, these spaces lead to approximations of general
Helmholtz solutions that are very accurate, stable in computer arithmetic, and effective for large
frequencies. We also show similar results for the conforming partition of unity method.

<p align="right"><sub>Image by <a href="https://github.com/EmileParolin"><em>Emile Parolin</em></a></sub></p>

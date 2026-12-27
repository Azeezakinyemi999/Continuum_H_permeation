"""Hydrogen permeation model: Levels 1-3, each with or without Level 6.

A hierarchy of steady-state analytical models for hydrogen transport through an
oxide-coated alloy wall: perfect metal (L1), oxide layer (L2), defective oxide
on a perfect metal (L3), and surface dissociation kinetics (L6) on top of any
of them. The metal always has its lattice diffusivity.

All material data and operating conditions resolve through the single switch in
:mod:`calculations.config.model_config`; read that module before changing a study.

This package deliberately re-exports nothing. Import from the module that owns the
function, so each name has exactly one import path.
"""

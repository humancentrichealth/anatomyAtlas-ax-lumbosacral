# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Axis-separable common registration without anisotropic cross-axis shear."""
from math import tanh

def longitudinal(y):
    return y-.0082*tanh((y+.088)/.0145)

def landmark(point):
    x,y,z=point
    return x,longitudinal(y),z-.0112*tanh((z+.0065)/.0175)

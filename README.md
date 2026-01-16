# Cell Aggregation (Fortran)

This repository contains a Fortran subroutine that computes
cell–cell interaction forces between human red blood cells in shear flow.

## Description
The subroutine evaluates aggregation forces using the following:
- Cell pairs are filtered based on centroid to centroid proximity. 
- vertex to vertex distance checks
- Interaction forces are nonlinear computed based on vertex to vertex distance. 

## Notes
This is a standalone code subroutine includes solver specific files (e.g., param_com.com) are not included  
## Language
Fortran

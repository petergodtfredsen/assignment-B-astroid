# -*- coding: utf-8 -*-
"""
@Project: LinalgDat2022
@File: GaussExtensions.py

@Description: Project B Gauss extensions

"""

import math

from sys import path
path.append('../Core')
from Vector import Vector
from Matrix import Matrix

TOL = 1e-9

def AugmentRight(A: Matrix, v: Vector) -> Matrix:
   
    M = A.M_Rows
    N = A.N_Cols
    if v.size() != M:
        raise ValueError("number of rows of A and length of v differ.")

    B = Matrix(M, N + 1)
    for i in range(M):
        for j in range(N):
            B[i, j] = A[i, j]
        B[i, N] = v[i]
    return B


def ElementaryRowReplacement(A: Matrix, i: int, m: float, j: int) -> Matrix:
   
    for k in range(A.N_Cols):
        A[i, k] = A[i, k] + m * A[j, k]
        
    return A


def ElementaryRowInterchange(A: Matrix, i: int, j : int) -> Matrix:
   
    for k in range(A.N_Cols):
        temp = A[i, k]
        A[i, k] = A[j, k]
        A[j, k] = temp
        
    return A


def ElementaryRowScaling(A: Matrix, i: int, c: float) -> Matrix:
  
    for k in range(A.N_Cols):
        A[i, k] = c * A[i, k]
        
    return A


def ForwardReduction(A: Matrix) -> Matrix:
   
    rows = A.M_Rows
    cols = A.N_Cols

    pivot_row = 0
    for pivot_col in range(cols):
        if pivot_row >= rows:
            break

        # find the pivot row
        pivot = pivot_row
        while pivot < rows and abs(A[pivot, pivot_col]) <= TOL:
            pivot += 1

        #No pivot in this column, move to the next column
        if pivot == rows:
            continue

        #Move pivot row into posistion
        ElementaryRowInterchange(A, pivot_row, pivot)

        #Eliminate entries below pivot
        for r in range(pivot_row + 1, rows):
            if abs(A[r, pivot_col]) > TOL:
                factor = -A[r, pivot_col] / A[pivot_row, pivot_col]
                ElementaryRowReplacement(A, r, factor, pivot_row)
        pivot_row += 1  

    return A


def BackwardReduction(A: Matrix) -> Matrix:

    rows = A.M_Rows
    cols = A.N_Cols

    #Start from bottom row
    for i in range(rows - 1, -1, -1):

        #Find pivot column
        pivot_col = -1
        for j in range(cols):
            if abs(A[i, j]) > TOL:
                pivot_col = j
                break
        #Skip zero rows
        if pivot_col == -1:
            continue
        #Scale pivot row so pivot becomes 1
        pivot = A[i, pivot_col]
        ElementaryRowScaling(A, i, 1 / pivot)
        #Eliminate entries above pivot
        for r in range(i):
            if abs(A[r, pivot_col]) > TOL:
                factor = -A[r, pivot_col]
                ElementaryRowReplacement(A, r, factor, i)
    return A


def GaussElimination(A: Matrix, v: Vector) -> Vector:

    #Create augmented matrix [A | v]
    Aug = Matrix(A.M_Rows, A.N_Cols + 1)

    #Copy A into augmented matrix
    for i in range(A.M_Rows):
        for j in range(A.N_Cols):
            Aug[i, j] = A[i, j]

    #Add vector v as last column
    for i in range(A.M_Rows):
        Aug[i, A.N_Cols] = v[i]

    #Perform Gauss elimination
    Aug = ForwardReduction(Aug)
    Aug = BackwardReduction(Aug)    

    #Extract solution vector
    x = Vector(A.N_Cols)

    for i in range(A.N_Cols):
        x[i] = Aug[i, A.N_Cols]

    return x
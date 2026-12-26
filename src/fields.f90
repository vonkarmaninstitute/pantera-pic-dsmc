! Copyright (C) 2025 von Karman Institute for Fluid Dynamics (VKI)
!
! This file is part of PANTERA PIC-DSMC, a software for the simulation
! of rarefied gases and plasmas using particles.
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.

! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.

! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <https://www.gnu.org/licenses/>.PANTERA PIC-DSMC

! Contains Electromagnetic fields related code

MODULE fields

#include <petsc/finclude/petsc.h>

   USE global
   USE screen
   USE tools
   USE grid_and_partition

   USE petsc

   IMPLICIT NONE

   Mat Amat, Jmat, Jmfmat, Qmat, Rmat, Qmatfact, Pmat
   Vec bvec, xvec, x_seq, solvec_seq, xvec_seq, rvec, solvec
   VecScatter ctx
   KSP ksp, kspnk
   PetscInt one, maxit, maxf, its
   PetscInt Istart, Iend
   PetscReal val, norm, f0, stol, rtol, abstol
   PetscScalar, POINTER :: PHI_FIELD_TEMP(:)
   !PetscScalar, POINTER :: PHIBAR_FIELD(:)
   !PetscScalar, POINTER :: PHI_FIELD_OLD(:)
   KSPConvergedReason reason
   SNESConvergedReason snesreason
   PC pc, pcnk
   SNES snes
   SNESLineSearch linesearch
   PetscViewer viewer
   IS rowperm, colperm
   MatFactorInfo  info
   PetscBool flg, matrix_free


   REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: CELL_NE, CELL_TE

   CONTAINS



   SUBROUTINE PETSC_INIT

      CALL PetscInitialize(PETSC_NULL_CHARACTER,ierr)
      !PetscCallMPIA(MPI_Comm_size(PETSC_COMM_WORLD,size,ierr)) ---> N_MPI_THREADS
      !PetscCallMPIA(MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr)) ---> PROC_ID

      CALL PetscPopSignalHandler(ierr)

   END SUBROUTINE PETSC_INIT


   
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE ASSEMBLE_POISSON -> Prepares the linear system for the solution  !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE ASSEMBLE_POISSON

      IMPLICIT NONE

      INTEGER :: I, J, IG, IPG
      INTEGER :: ICENTER, INORTH, IEAST, ISOUTH, IWEST
      INTEGER :: SIZE
      REAL(KIND=8) :: HX, HY
      REAL(KIND=8) :: AX, AY, BX, BY, CX, CY, H1X, H2X, H1Y, H2Y, R
      REAL(KIND=8) :: X1, X2, X3, Y1, Y2, Y3
      REAL(KIND=8) :: K11, K22, K33, K12, K23, K13, AREA, EDGELENGTH, FACEAREA
      INTEGER :: V1, V2, V3, V4
      INTEGER :: P, Q, VP, VQ, VMN
      REAL(KIND=8) :: KIJ, VOLUME, LENGTH, BIAS
      INTEGER :: EDGE_PG
      LOGICAL, DIMENSION(:), ALLOCATABLE :: IS_UNUSED
      REAL(KIND=8) :: EPS_REL

      SIZE = NNODES

      IF (.NOT. ALLOCATED(RHS)) ALLOCATE(RHS(0:SIZE-1))
      RHS = 0.d0

      !IF (.NOT. ALLOCATED(PHI_FIELD)) ALLOCATE(PHI_FIELD(0:SIZE-1))
      !PHI_FIELD = 0.d0

      IF (.NOT. ALLOCATED(DIRICHLET)) ALLOCATE(DIRICHLET(0:SIZE-1))
      IF (.NOT. ALLOCATED(IS_DIRICHLET)) ALLOCATE(IS_DIRICHLET(0:SIZE-1))
      IS_DIRICHLET = .FALSE.

      IF (.NOT. ALLOCATED(NEUMANN)) ALLOCATE(NEUMANN(0:SIZE-1))
      NEUMANN = 0.d0
      IF (.NOT. ALLOCATED(IS_NEUMANN)) ALLOCATE(IS_NEUMANN(0:SIZE-1))
      IS_NEUMANN = .FALSE.

      IF (.NOT. ALLOCATED(IS_CONDUCTIVE)) ALLOCATE(IS_CONDUCTIVE(0:SIZE-1))
      IS_CONDUCTIVE = .FALSE.
      IF (.NOT. ALLOCATED(CONDUCTOR_NODEMAP)) ALLOCATE(CONDUCTOR_NODEMAP(0:SIZE-1))
      CONDUCTOR_NODEMAP = -1
      IF (.NOT. ALLOCATED(CONDUCTOR_PGMAP)) ALLOCATE(CONDUCTOR_PGMAP(0:SIZE-1))
      CONDUCTOR_PGMAP = -1
      IF (.NOT. ALLOCATED(CONDUCTOR_BIASMAP)) ALLOCATE(CONDUCTOR_BIASMAP(0:SIZE-1))
      CONDUCTOR_BIASMAP = 0.d0

      one = 1

      CALL MatDestroy(Amat,ierr)
      CALL MatCreate(PETSC_COMM_WORLD,Amat,ierr)
      CALL MatSetSizes( Amat,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
      CALL MatSetType( Amat, MATMPIAIJ, ierr)
      !CALL MatSetOption(Amat,MAT_SPD,PETSC_TRUE,ierr)
      CALL MatMPIAIJSetPreallocation(Amat,100,PETSC_NULL_INTEGER_ARRAY,100,PETSC_NULL_INTEGER_ARRAY, ierr)
      CALL MatSetFromOptions( Amat, ierr)
      CALL MatSetUp( Amat, ierr)
      CALL MatGetOwnershipRange( Amat, Istart, Iend, ierr)

      CALL MatSetOption(Amat, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE, ierr)

      CALL VecDestroy(xvec,ierr)
      CALL MatCreateVecs( Amat, PETSC_NULL_VEC, xvec, ierr)
      CALL VecSetFromOptions( xvec, ierr)
      CALL VecDestroy(bvec,ierr)
      CALL VecDuplicate( xvec, bvec, ierr)


      ! At this point, populate the matrix
      IF (GRID_TYPE == UNSTRUCTURED) THEN
         IF (DIMS == 1) THEN

            ALLOCATE(IS_UNUSED(0:SIZE-1))
            IS_UNUSED = .TRUE.

            DO I = 1, NCELLS
               V1 = U1D_GRID%CELL_NODES(1,I)
               V2 = U1D_GRID%CELL_NODES(2,I)
               IS_UNUSED(V1-1) = .FALSE.; IS_UNUSED(V2-1) = .FALSE.
               DO J = 1, 2
                  EDGE_PG = U1D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                        IF (J==1) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN
                        IF (J==1) THEN
                           IS_NEUMANN(V1-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           IS_NEUMANN(V2-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == CONDUCTIVE_BC) THEN
                        IF (J==1) THEN
                           IS_CONDUCTIVE(V1-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V1
                           END IF
                           CONDUCTOR_NODEMAP(V1-1) = VMN-1

                           CONDUCTOR_PGMAP(V1-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V1-1) = BIAS
                        ELSE IF (J==2) THEN
                           IS_CONDUCTIVE(V2-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V2
                           END IF
                           CONDUCTOR_NODEMAP(V2-1) = VMN-1

                           CONDUCTOR_BIASMAP(V2-1) = BIAS
                           CONDUCTOR_PGMAP(V2-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                        END IF
                     END IF
                  END IF
               END DO
            END DO


            IF (PIC_TYPE == EXPLICITLIMITED) THEN
               CALL COMPUTE_DENSITY_TEMPERATURE(particles)
               IF (.NOT. ALLOCATED(DXLDRATIO)) ALLOCATE(DXLDRATIO(NCELLS))
               DO I = 1, NCELLS
                  LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
                  IF (CELL_TE(I) > 0) THEN
                     DXLDRATIO(I) = LENGTH**2*(CELL_NE(I)*QE**2/(EPS0*KB*CELL_TE(I)))
                     !WRITE(*,*) 'Cell ', I, ' T= ', CELL_TE(I), ' n= ', CELL_NE(I), ' dx^2/lD^2= ', RATIO
                  ELSE
                     DXLDRATIO(I) = 0
                  END IF
               END DO
            END IF


            DO I = 1, NCELLS
               IF (U1D_GRID%CELL_PG(I) == -1) THEN
                  EPS_REL = 1.d0
               ELSE
                  EPS_REL = GRID_BC(U1D_GRID%CELL_PG(I))%EPS_REL
               END IF
               LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
               V1 = U1D_GRID%CELL_NODES(1,I)
               V2 = U1D_GRID%CELL_NODES(2,I)

               DO P = 1, 2
                  VP = U1D_GRID%CELL_NODES(P,I) - 1
                  IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
                  IF (VP >= Istart .AND. VP < Iend) THEN 
                     IF (.NOT. IS_DIRICHLET(VP)) THEN
                        DO Q = 1, 2
                           VQ = U1D_GRID%CELL_NODES(Q,I) - 1
                           IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                           
                           KIJ = LENGTH * U1D_GRID%BASIS_COEFFS(1,P,I)*U1D_GRID%BASIS_COEFFS(1,Q,I) * EPS_REL

                           IF (PIC_TYPE == EXPLICITLIMITED) KIJ = KIJ * (1. + DXLDRATIO(I))
                           CALL MatSetValue(Amat,VP,VQ,KIJ,ADD_VALUES,ierr)
                        END DO
                     END IF
                  END IF
               END DO

               !!! OLDER ROUTINE, BUT EQUIVALENT, REPLACED BY THE ABOVE FOR BETTER HANDLING !!!
               ! K11 = 1.0/LENGTH*EPS_REL
               ! K22 = 1.0/LENGTH*EPS_REL
               ! K12 =-1.0/LENGTH*EPS_REL


               ! IF (PIC_TYPE == EXPLICITLIMITED) THEN
               !    K11 = K11 * (1. + DXLDRATIO(I))
               !    K22 = K22 * (1. + DXLDRATIO(I))
               !    K12 = K12 * (1. + DXLDRATIO(I))
               ! END IF

               ! ! We need to ADD to a sparse matrix entry.
               ! IF (V1-1 >= Istart .AND. V1-1 < Iend) THEN
               !    IF (.NOT. IS_DIRICHLET(V1-1)) THEN
               !       CALL MatSetValue(Amat,V1-1,V1-1,K11,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V1-1,V2-1,K12,ADD_VALUES,ierr)
               !    END IF
               ! END IF
               ! IF (V2-1 >= Istart .AND. V2-1 < Iend) THEN
               !    IF (.NOT. IS_DIRICHLET(V2-1)) THEN
               !       CALL MatSetValue(Amat,V2-1,V1-1,K12,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V2-1,V2-1,K22,ADD_VALUES,ierr)
               !    END IF
               ! END IF

               DO J = 1, 2
                  EDGE_PG = U1D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG == -1) CYCLE
                  IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN

                     IF (J==1) THEN
                        IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                           NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD
                        END IF
                     ELSE IF (J==2) THEN
                        IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                           NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD
                        END IF
                     END IF

                  END IF
               END DO

            END DO

         ELSE IF (DIMS == 2) THEN

            ALLOCATE(IS_UNUSED(0:SIZE-1))
            IS_UNUSED = .TRUE.

            DO I = 1, NCELLS
               V1 = U2D_GRID%CELL_NODES(1,I)
               V2 = U2D_GRID%CELL_NODES(2,I)
               V3 = U2D_GRID%CELL_NODES(3,I)
               IS_UNUSED(V1-1) = .FALSE.; IS_UNUSED(V2-1) = .FALSE.; IS_UNUSED(V3-1) = .FALSE.
               DO J = 1, 3
                  EDGE_PG = U2D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                        IF (J==1) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.; IS_DIRICHLET(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.; IS_DIRICHLET(V3-1) = .TRUE.
                        ELSE
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V3-1) = .TRUE.; IS_DIRICHLET(V1-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN
                        IF (J==1) THEN
                           IS_NEUMANN(V1-1) = .TRUE.; IS_NEUMANN(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           IS_NEUMANN(V2-1) = .TRUE.; IS_NEUMANN(V3-1) = .TRUE.
                        ELSE
                           IS_NEUMANN(V3-1) = .TRUE.; IS_NEUMANN(V1-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == CONDUCTIVE_BC) THEN
                        IF (J==1) THEN
                           IS_CONDUCTIVE(V1-1) = .TRUE.
                           IS_CONDUCTIVE(V2-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V1
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V1-1) = VMN-1
                           CONDUCTOR_NODEMAP(V2-1) = VMN-1

                           CONDUCTOR_PGMAP(V1-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V2-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V1-1) = BIAS
                           CONDUCTOR_BIASMAP(V2-1) = BIAS
                        ELSE IF (J==2) THEN
                           IS_CONDUCTIVE(V2-1) = .TRUE.
                           IS_CONDUCTIVE(V3-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V2
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V2-1) = VMN-1
                           CONDUCTOR_NODEMAP(V3-1) = VMN-1

                           CONDUCTOR_PGMAP(V2-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V3-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V2-1) = BIAS
                           CONDUCTOR_BIASMAP(V3-1) = BIAS
                        ELSE
                           IS_CONDUCTIVE(V1-1) = .TRUE.
                           IS_CONDUCTIVE(V3-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V3
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V3-1) = VMN-1
                           CONDUCTOR_NODEMAP(V1-1) = VMN-1

                           CONDUCTOR_PGMAP(V3-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V1-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V3-1) = BIAS
                           CONDUCTOR_BIASMAP(V1-1) = BIAS
                        END IF
                     END IF
                  END IF
               END DO
            END DO

            IF (BOOL_BIASED_BC) THEN
               DO I = 0, NNODES - 1
                  IF (CONDUCTOR_PGMAP(I) /= -1) THEN
                     IPG = CONNECTED_COND_SURFACES(CONDUCTOR_PGMAP(I))%BIAS_CONDUCTOR_PART_ID

                     IF (IPG /= -1) THEN
                        VMN = CONNECTED_COND_SURFACES(IPG)%MASTER_NODE - 1
                        CONDUCTOR_NODEMAP(I) = VMN
                     END IF
                  END IF
               END DO
            END IF

            IF (PIC_TYPE == EXPLICITLIMITED) THEN
               CALL COMPUTE_DENSITY_TEMPERATURE(particles)
               IF (.NOT. ALLOCATED(DXLDRATIO)) ALLOCATE(DXLDRATIO(NCELLS))
               DO I = 1, NCELLS
                  AREA = U2D_GRID%CELL_AREAS(I)
                  IF (CELL_TE(I) > 0) THEN
                     DXLDRATIO(I) = AREA*(CELL_NE(I)*QE**2/(EPS0*KB*CELL_TE(I)))
                     !WRITE(*,*) 'Cell ', I, ' T= ', CELL_TE(I), ' n= ', CELL_NE(I), ' dx^2/lD^2= ', RATIO
                  ELSE
                     DXLDRATIO(I) = 0
                  END IF
               END DO
            END IF


            DO I = 1, NCELLS
               IF (U2D_GRID%CELL_PG(I) == -1) THEN
                  EPS_REL = 1.d0
               ELSE
                  EPS_REL = GRID_BC(U2D_GRID%CELL_PG(I))%EPS_REL
               END IF
               AREA = U2D_GRID%CELL_AREAS(I)
               V1 = U2D_GRID%CELL_NODES(1,I)
               V2 = U2D_GRID%CELL_NODES(2,I)
               V3 = U2D_GRID%CELL_NODES(3,I)
               Y1 = U2D_GRID%NODE_COORDS(2, V1)
               Y2 = U2D_GRID%NODE_COORDS(2, V2)
               Y3 = U2D_GRID%NODE_COORDS(2, V3)

               DO P = 1, 3
                  VP = U2D_GRID%CELL_NODES(P,I) - 1
                  IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
                  IF (VP >= Istart .AND. VP < Iend) THEN 
                     IF (.NOT. IS_DIRICHLET(VP)) THEN
                        DO Q = 1, 3
                           VQ = U2D_GRID%CELL_NODES(Q,I) - 1
                           IF (IS_CONDUCTIVE(VQ)) THEN
                              IPG = CONDUCTOR_PGMAP(VQ)
                              VQ = CONDUCTOR_NODEMAP(VQ)
                           END IF

                           KIJ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I) &
                                     + U2D_GRID%BASIS_COEFFS(2,P,I)*U2D_GRID%BASIS_COEFFS(2,Q,I)) * EPS_REL

                           IF (PIC_TYPE == EXPLICITLIMITED) KIJ = KIJ * (1. + DXLDRATIO(I))
                           IF (AXI) KIJ = KIJ * (Y1+Y2+Y3)/3.
                           CALL MatSetValue(Amat,VP,VQ,KIJ,ADD_VALUES,ierr)
                           IF (IS_CONDUCTIVE(VQ)) THEN
                              CONNECTED_COND_SURFACES(IPG)%BIAS_RHS = CONNECTED_COND_SURFACES(IPG)%BIAS_RHS &
                              - KIJ*CONNECTED_COND_SURFACES(IPG)%BIAS_VOLTAGE
                           END IF
                        END DO
                     END IF
                  END IF
               END DO

               !!! OLDER ROUTINE, BUT EQUIVALENT, REPLACED BY THE ABOVE FOR BETTER HANDLING !!!
               ! X1 = U2D_GRID%NODE_COORDS(1, V1)
               ! X2 = U2D_GRID%NODE_COORDS(1, V2)
               ! X3 = U2D_GRID%NODE_COORDS(1, V3)
               ! Y1 = U2D_GRID%NODE_COORDS(2, V1)
               ! Y2 = U2D_GRID%NODE_COORDS(2, V2)
               ! Y3 = U2D_GRID%NODE_COORDS(2, V3)
               ! K11 = 0.25*((Y2-Y3)**2 + (X2-X3)**2)/AREA*EPS_REL
               ! K22 = 0.25*((Y1-Y3)**2 + (X1-X3)**2)/AREA*EPS_REL
               ! K33 = 0.25*((Y2-Y1)**2 + (X2-X1)**2)/AREA*EPS_REL
               ! K12 =-0.25*((Y2-Y3)*(Y1-Y3) + (X2-X3)*(X1-X3))/AREA*EPS_REL
               ! K23 = 0.25*((Y1-Y3)*(Y2-Y1) + (X1-X3)*(X2-X1))/AREA*EPS_REL
               ! K13 =-0.25*((Y2-Y3)*(Y2-Y1) + (X2-X3)*(X2-X1))/AREA*EPS_REL
               ! IF (AXI) THEN
               !    K11 = K11*(Y1+Y2+Y3)/3.
               !    K22 = K22*(Y1+Y2+Y3)/3.
               !    K33 = K33*(Y1+Y2+Y3)/3.
               !    K12 = K12*(Y1+Y2+Y3)/3.
               !    K23 = K23*(Y1+Y2+Y3)/3.
               !    K13 = K13*(Y1+Y2+Y3)/3.
               ! END IF

               ! IF (PIC_TYPE == EXPLICITLIMITED) THEN
               !    K11 = K11 * (1. + DXLDRATIO(I))
               !    K22 = K22 * (1. + DXLDRATIO(I))
               !    K33 = K33 * (1. + DXLDRATIO(I))
               !    K12 = K12 * (1. + DXLDRATIO(I))
               !    K23 = K23 * (1. + DXLDRATIO(I))
               !    K13 = K13 * (1. + DXLDRATIO(I))
               ! END IF

               ! ! We need to ADD to a sparse matrix entry.
               ! IF (V1-1 >= Istart .AND. V1-1 < Iend) THEN
               !    IF (.NOT. IS_DIRICHLET(V1-1)) THEN
               !       CALL MatSetValue(Amat,V1-1,V1-1,K11,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V1-1,V2-1,K12,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V1-1,V3-1,K13,ADD_VALUES,ierr)
               !    END IF
               ! END IF
               ! IF (V2-1 >= Istart .AND. V2-1 < Iend) THEN
               !    IF (.NOT. IS_DIRICHLET(V2-1)) THEN
               !       CALL MatSetValue(Amat,V2-1,V1-1,K12,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V2-1,V3-1,K23,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V2-1,V2-1,K22,ADD_VALUES,ierr)
               !    END IF
               ! END IF
               ! IF (V3-1 >= Istart .AND. V3-1 < Iend) THEN
               !    IF (.NOT. IS_DIRICHLET(V3-1)) THEN
               !       CALL MatSetValue(Amat,V3-1,V1-1,K13,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V3-1,V2-1,K23,ADD_VALUES,ierr)
               !       CALL MatSetValue(Amat,V3-1,V3-1,K33,ADD_VALUES,ierr)
               !    END IF
               ! END IF

               DO J = 1, 3
                  EDGE_PG = U2D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG == -1) CYCLE
                  IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN

                     IF (J==1) THEN
                        EDGELENGTH = SQRT((X2-X1)**2 + (Y2-Y1)**2)
                        IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                           NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
                        END IF
                        IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                           NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
                        END IF
                     ELSE IF (J==2) THEN
                        EDGELENGTH = SQRT((X3-X2)**2 + (Y3-Y2)**2)
                        IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                           NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
                        END IF
                        IF (.NOT. IS_DIRICHLET(V3-1)) THEN
                           NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
                        END IF
                     ELSE
                        EDGELENGTH = SQRT((X1-X3)**2 + (Y1-Y3)**2)
                        IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                           NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
                        END IF
                        IF (.NOT. IS_DIRICHLET(V3-1)) THEN
                           NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
                        END IF
                     END IF

                  END IF
               END DO

            END DO

         ELSE IF (DIMS == 3) THEN

            ALLOCATE(IS_UNUSED(0:SIZE-1))
            IS_UNUSED = .TRUE.

            DO I = 1, NCELLS
               V1 = U3D_GRID%CELL_NODES(1,I)
               V2 = U3D_GRID%CELL_NODES(2,I)
               V3 = U3D_GRID%CELL_NODES(3,I)
               V4 = U3D_GRID%CELL_NODES(4,I)
               IS_UNUSED(V1-1) = .FALSE.; IS_UNUSED(V2-1) = .FALSE.
               IS_UNUSED(V3-1) = .FALSE.; IS_UNUSED(V4-1) = .FALSE.

               DO J = 1, 4
                  EDGE_PG = U3D_GRID%CELL_FACES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                        IF (J==1) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                           IS_DIRICHLET(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V4-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V2-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                        ELSE IF (J == 3) THEN
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V4-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                        ELSE
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V4-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN
                        IF (J==1) THEN
                           IS_NEUMANN(V1-1) = .TRUE.
                           IS_NEUMANN(V3-1) = .TRUE.
                           IS_NEUMANN(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           IS_NEUMANN(V1-1) = .TRUE.
                           IS_NEUMANN(V2-1) = .TRUE.
                           IS_NEUMANN(V4-1) = .TRUE.
                        ELSE IF (J==3) THEN
                           IS_NEUMANN(V2-1) = .TRUE.
                           IS_NEUMANN(V3-1) = .TRUE.
                           IS_NEUMANN(V4-1) = .TRUE.
                        ELSE
                           IS_NEUMANN(V1-1) = .TRUE.
                           IS_NEUMANN(V4-1) = .TRUE.
                           IS_NEUMANN(V3-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == CONDUCTIVE_BC) THEN
                        IF (J==1) THEN
                           IS_CONDUCTIVE(V1-1) = .TRUE.
                           IS_CONDUCTIVE(V3-1) = .TRUE.
                           IS_CONDUCTIVE(V2-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V1
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V1-1) = VMN-1
                           CONDUCTOR_NODEMAP(V2-1) = VMN-1
                           CONDUCTOR_NODEMAP(V3-1) = VMN-1

                           CONDUCTOR_PGMAP(V1-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V2-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V3-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V1-1) = BIAS
                           CONDUCTOR_BIASMAP(V2-1) = BIAS
                           CONDUCTOR_BIASMAP(V3-1) = BIAS
                        ELSE IF (J==2) THEN
                           IS_CONDUCTIVE(V1-1) = .TRUE.
                           IS_CONDUCTIVE(V2-1) = .TRUE.
                           IS_CONDUCTIVE(V4-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V2
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V1-1) = VMN-1
                           CONDUCTOR_NODEMAP(V2-1) = VMN-1
                           CONDUCTOR_NODEMAP(V4-1) = VMN-1

                           CONDUCTOR_PGMAP(V1-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V2-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V4-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V1-1) = BIAS
                           CONDUCTOR_BIASMAP(V2-1) = BIAS
                           CONDUCTOR_BIASMAP(V4-1) = BIAS
                        ELSE IF (J == 3) THEN
                           IS_CONDUCTIVE(V2-1) = .TRUE.
                           IS_CONDUCTIVE(V3-1) = .TRUE.
                           IS_CONDUCTIVE(V4-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V3
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V2-1) = VMN-1
                           CONDUCTOR_NODEMAP(V3-1) = VMN-1
                           CONDUCTOR_NODEMAP(V4-1) = VMN-1

                           CONDUCTOR_PGMAP(V2-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V3-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V4-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V2-1) = BIAS
                           CONDUCTOR_BIASMAP(V3-1) = BIAS
                           CONDUCTOR_BIASMAP(V4-1) = BIAS
                        ELSE
                           IS_CONDUCTIVE(V1-1) = .TRUE.
                           IS_CONDUCTIVE(V4-1) = .TRUE.
                           IS_CONDUCTIVE(V3-1) = .TRUE.

                           IF (CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE == -1) THEN
                              CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE = V4
                           END IF
                           VMN = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%MASTER_NODE
                           BIAS = CONNECTED_COND_SURFACES(GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID)%BIAS_VOLTAGE
                           CONDUCTOR_NODEMAP(V1-1) = VMN-1
                           CONDUCTOR_NODEMAP(V4-1) = VMN-1
                           CONDUCTOR_NODEMAP(V3-1) = VMN-1

                           CONDUCTOR_PGMAP(V1-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V4-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_PGMAP(V3-1) = GRID_BC(EDGE_PG)%CONDUCTIVE_PART_ID
                           CONDUCTOR_BIASMAP(V1-1) = BIAS
                           CONDUCTOR_BIASMAP(V4-1) = BIAS
                           CONDUCTOR_BIASMAP(V3-1) = BIAS
                        END IF
                     END IF
                  END IF
               END DO
            END DO

            IF (BOOL_BIASED_BC) THEN
               DO I = 0, NNODES - 1
                  IF (CONDUCTOR_PGMAP(I) /= -1) THEN
                     IPG = CONNECTED_COND_SURFACES(CONDUCTOR_PGMAP(I))%BIAS_CONDUCTOR_PART_ID

                     IF (IPG /= -1) THEN
                        VMN = CONNECTED_COND_SURFACES(IPG)%MASTER_NODE - 1
                        CONDUCTOR_NODEMAP(I) = VMN
                     END IF
                  END IF
               END DO
            END IF


            IF (PIC_TYPE == EXPLICITLIMITED) THEN
               CALL COMPUTE_DENSITY_TEMPERATURE(particles)
               IF (.NOT. ALLOCATED(DXLDRATIO)) ALLOCATE(DXLDRATIO(NCELLS))
               DO I = 1, NCELLS
                  VOLUME = U3D_GRID%CELL_VOLUMES(I)

                  IF (CELL_TE(I) > 0) THEN
                     DXLDRATIO(I) = VOLUME**(2./3.)*(CELL_NE(I)*QE**2/(EPS0*KB*CELL_TE(I)))
                     !WRITE(*,*) 'Cell ', I, ' T= ', CELL_TE(I), ' n= ', CELL_NE(I), ' dx^2/lD^2= ', RATIO
                  ELSE
                     DXLDRATIO(I) = 0
                  END IF
               END DO
            END IF


            DO I = 1, NCELLS
               IF (U3D_GRID%CELL_PG(I) == -1) THEN
                  EPS_REL = 1.d0
               ELSE
                  EPS_REL = GRID_BC(U3D_GRID%CELL_PG(I))%EPS_REL
               END IF
               VOLUME = U3D_GRID%CELL_VOLUMES(I)

               V1 = U3D_GRID%CELL_NODES(1,I)
               V2 = U3D_GRID%CELL_NODES(2,I)
               V3 = U3D_GRID%CELL_NODES(3,I)
               V4 = U3D_GRID%CELL_NODES(4,I)

               DO P = 1, 4

                  VP = U3D_GRID%CELL_NODES(P,I) - 1
                  IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
                  IF (VP >= Istart .AND. VP < Iend) THEN
                     IF (.NOT. IS_DIRICHLET(VP)) THEN
                        DO Q = 1, 4
                           VQ = U3D_GRID%CELL_NODES(Q,I) - 1
                           IF (IS_CONDUCTIVE(VQ)) THEN
                              IPG = CONDUCTOR_PGMAP(VQ)
                              VQ = CONDUCTOR_NODEMAP(VQ)
                           END IF

                           KIJ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                                       + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                                       + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I)) * EPS_REL

                           IF (PIC_TYPE == EXPLICITLIMITED) KIJ = KIJ * (1. + DXLDRATIO(I))
                           CALL MatSetValue(Amat,VP,VQ,KIJ,ADD_VALUES,ierr)
                           IF (IS_CONDUCTIVE(VQ)) THEN
                              CONNECTED_COND_SURFACES(IPG)%BIAS_RHS = CONNECTED_COND_SURFACES(IPG)%BIAS_RHS &
                              - KIJ*CONNECTED_COND_SURFACES(IPG)%BIAS_VOLTAGE
                           END IF
                        END DO
                     END IF
                  END IF
               END DO

               DO J = 1, 4
                  EDGE_PG = U3D_GRID%CELL_FACES_PG(J, I)
                  IF (EDGE_PG == -1) CYCLE
                  IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN

                     FACEAREA = U3D_GRID%FACE_AREA(J, I)
                     IF (J==1) THEN
                        IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                           NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V3-1)) THEN
                           NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                           NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                     ELSE IF (J==2) THEN
                        IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                           NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                           NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V4-1)) THEN
                           NEUMANN(V4-1) = NEUMANN(V4-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                     ELSE IF (J==3) THEN
                        IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                           NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V3-1)) THEN
                           NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V4-1)) THEN
                           NEUMANN(V4-1) = NEUMANN(V4-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                     ELSE
                        IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                           NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V4-1)) THEN
                           NEUMANN(V4-1) = NEUMANN(V4-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                        IF (.NOT. IS_DIRICHLET(V3-1)) THEN
                           NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * FACEAREA/3.
                        END IF
                     END IF
                  END IF
               END DO
            END DO
         END IF

         DO I = 1, NNODES
            IF (IS_UNUSED(I-1)) THEN
               !CALL MatSetValue(Amat,I-1,I-1,1.d0,ADD_VALUES,ierr)
               IS_DIRICHLET(I-1) = .TRUE.
               DIRICHLET(I-1) = 0.d0
            END IF
         END DO
         DEALLOCATE(IS_UNUSED)

      ELSE
         IF (DIMS == 1) THEN
            DO I = 0, NPX-1

               IF (I < Istart .OR. I >= Iend) CYCLE ! Each proc populates part of the matrix.
               ICENTER = I
               IEAST = I+1
               IWEST = I-1

               IF ((I == 0) .OR. (I == NPX-1)) THEN
                  ! Boundary point
                  DIRICHLET(ICENTER) = 0.d0
                  IS_DIRICHLET(ICENTER) = .TRUE.

               ELSE
                  ! Interior point.

                  IF (GRID_TYPE == RECTILINEAR_UNIFORM) THEN
                     HX = (XMAX-XMIN)/DBLE(NX)
                     AX = 1./(HX*HX)
                     CX = AX
                     BX = -AX-CX
                  ELSE
                     H1X = XSIZE(I)
                     H2X = XSIZE(I+1)

                     AX = 2./(H1X*(H1X+H2X))
                     CX = 2./(H2X*(H1X+H2X))
                     BX = -AX-CX
                  END IF
                        
                  CALL MatSetValue(Amat,ICENTER,ICENTER,BX,INSERT_VALUES,ierr)
                  CALL MatSetValue(Amat,ICENTER,IEAST,CX,INSERT_VALUES,ierr)
                  CALL MatSetValue(Amat,ICENTER,IWEST,AX,INSERT_VALUES,ierr)

               END IF

            END DO
         ELSE IF (DIMS == 2) THEN
            DO I = 0, NPX-1
               DO J = 0, NPY-1


                  ICENTER = I+(NPX)*J
                  IF (ICENTER < Istart .OR. ICENTER >= Iend) CYCLE ! Each proc populates part of the matrix.
                  IEAST = I+(NPX)*J+1
                  IWEST = I+(NPX)*J-1
                  INORTH = I+(NPX)*(J+1)
                  ISOUTH = I+(NPX)*(J-1)


                  ! Various configurations go here.
                  
                  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                  ! Plume 2d cartesian, full domain !
                  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                  IF ((I == 0) .OR. (I == NPX-1) .OR. (J == 0) .OR. (J == NPY-1)) THEN
                     ! Boundary point
                     ! CALL MatSetValue(Amat,ICENTER,ICENTER,1.d0,INSERT_VALUES,ierr)
                     ! On the boundary or on the rest of the PFG.
                     DIRICHLET(ICENTER) = 0.d0
                     IS_DIRICHLET(ICENTER) = .TRUE.


                  ELSE
                     ! Interior point.

                     IF (GRID_TYPE == RECTILINEAR_UNIFORM) THEN
                        HX = (XMAX-XMIN)/DBLE(NX)
                        HY = (YMAX-YMIN)/DBLE(NY)
                        AX = 1./(HX*HX)
                        CX = AX
                        BX = -AX-CX
                        AY = 1./(HY*HY)
                        CY = AY
                        BY = -AY-CY
                     ELSE
                        H1X = XSIZE(I)
                        H2X = XSIZE(I+1)
                        H1Y = YSIZE(J)
                        H2Y = YSIZE(J+1)

                        AX = 2./(H1X*(H1X+H2X))
                        CX = 2./(H2X*(H1X+H2X))
                        BX = -AX-CX

                        AY = 2./(H1Y*(H1Y+H2Y))
                        CY = 2./(H2Y*(H1Y+H2Y))
                        BY = -AY-CY
                     END IF
         
                     IF (AXI) THEN
                        IF (GRID_TYPE == RECTILINEAR_UNIFORM) THEN
                           R = YMIN + J*(YMAX-YMIN)/DBLE(NY)
                        ELSE
                           R = YCOORD(J+1)
                        END IF
                        AY = AY - 1./(R*(H1Y+H2Y))
                        CY = CY + 1./(R*(H1Y+H2Y))
                     END IF
                     
                     CALL MatSetValue(Amat,ICENTER,ICENTER,BX+BY,INSERT_VALUES,ierr)
                     CALL MatSetValue(Amat,ICENTER,INORTH,CY,INSERT_VALUES,ierr)
                     CALL MatSetValue(Amat,ICENTER,ISOUTH,AY,INSERT_VALUES,ierr)
                     CALL MatSetValue(Amat,ICENTER,IEAST,CX,INSERT_VALUES,ierr)
                     CALL MatSetValue(Amat,ICENTER,IWEST,AX,INSERT_VALUES,ierr)

                  END IF


               END DO
            END DO
         END IF
      END IF


      CALL MatAssemblyBegin(Amat,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Amat,MAT_FLUSH_ASSEMBLY,ierr)

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) THEN
            CALL MatSetValue(Amat,I,I,1.d0,INSERT_VALUES,ierr)
         ELSE IF (IS_CONDUCTIVE(I) .AND. CONDUCTOR_NODEMAP(I) /= I) THEN
            CALL MatSetValue(Amat,I,I,1.d0,INSERT_VALUES,ierr)
         END IF
      END DO

      CALL MatAssemblyBegin(Amat,MAT_FINAL_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Amat,MAT_FINAL_ASSEMBLY,ierr)

      !CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
      !CALL MatView(Amat,PETSC_VIEWER_STDOUT_WORLD,ierr)


   END SUBROUTINE ASSEMBLE_POISSON




   SUBROUTINE ASSEMBLE_AMPERE

      INTEGER :: I, J
      INTEGER :: SIZE
      REAL(KIND=8) :: X1, X2, X3, Y1, Y2, Y3, K11, K22, K33, K12, K23, K13, AREA, VOLUME, LENGTH
      REAL(KIND=8) :: K11TILDE, K22TILDE, K33TILDE, K12TILDE, K23TILDE, K13TILDE, KIJ
      INTEGER :: V1, V2, V3, V4, P, Q, VP, VQ
      INTEGER :: EDGE_PG
      LOGICAL, DIMENSION(:), ALLOCATABLE :: IS_UNUSED

      SIZE = NNODES

      IF (.NOT. ALLOCATED(RHS)) ALLOCATE(RHS(0:SIZE-1))
      RHS = 0.d0

      IF (.NOT. ALLOCATED(DIRICHLET)) ALLOCATE(DIRICHLET(0:SIZE-1))
      IF (.NOT. ALLOCATED(IS_DIRICHLET)) ALLOCATE(IS_DIRICHLET(0:SIZE-1))
      IS_DIRICHLET = .FALSE.

      IF (.NOT. ALLOCATED(NEUMANN)) ALLOCATE(NEUMANN(0:SIZE-1))
      NEUMANN = 0.d0
      IF (.NOT. ALLOCATED(IS_NEUMANN)) ALLOCATE(IS_NEUMANN(0:SIZE-1))
      IS_NEUMANN = .FALSE.


      ! Create the matrix in Sparse Triplet format.

      CALL MatDestroy(Amat,ierr)
      CALL MatCreate(PETSC_COMM_WORLD,Amat,ierr)
      CALL MatSetSizes( Amat,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
      CALL MatSetType( Amat, MATMPIAIJ, ierr)
      !CALL MatSetOption(Amat,MAT_SPD,PETSC_TRUE,ierr)
      CALL MatMPIAIJSetPreallocation(Amat,30,PETSC_NULL_INTEGER_ARRAY,30,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
      CALL MatSetFromOptions( Amat, ierr)
      CALL MatSetUp( Amat, ierr)
      CALL MatGetOwnershipRange( Amat, Istart, Iend, ierr)

      CALL MatCreateVecs( Amat, PETSC_NULL_VEC, xvec, ierr)
      CALL VecSetFromOptions( xvec, ierr)
      CALL VecDuplicate( xvec, bvec, ierr)


      ! At this point, populate the matrix
      IF (GRID_TYPE == UNSTRUCTURED) THEN
         ALLOCATE(IS_UNUSED(0:SIZE-1))
         IS_UNUSED = .TRUE.
         IF (DIMS == 1) THEN
            DO I = 1, NCELLS
               V1 = U2D_GRID%CELL_NODES(1,I)
               V2 = U2D_GRID%CELL_NODES(2,I)

               IS_UNUSED(V1-1) = .FALSE.; IS_UNUSED(V2-1) = .FALSE.
               DO J = 1, 2
                  EDGE_PG = U1D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC) THEN
                        IF (J==1) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN
                        IF (J==1) THEN
                           IS_NEUMANN(V1-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           IS_NEUMANN(V2-1) = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            END DO

            !IS_DIRICHLET(0) = .TRUE. ! DBDBDBDBDBDBDBDBDBDBDBDBDBDBDBDDBDBDBDBDBDBDB
            !DIRICHLET(0) = 0.d0

            DO I = 1, NCELLS
               LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
               V1 = U1D_GRID%CELL_NODES(1,I)
               V2 = U1D_GRID%CELL_NODES(2,I)


               K11 = 1.0/LENGTH
               K22 = 1.0/LENGTH
               K12 =-1.0/LENGTH


               ! We need to ADD to a sparse matrix entry.
               IF (V1-1 >= Istart .AND. V1-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                     CALL MatSetValue(Amat,V1-1,V1-1,(MASS_MATRIX(I)+1.)*K11,ADD_VALUES,ierr)
                     CALL MatSetValue(Amat,V1-1,V2-1,(MASS_MATRIX(I)+1.)*K12,ADD_VALUES,ierr)
                     val = PHI_FIELD(V1)*K11+PHI_FIELD(V2)*K12
                     CALL VecSetValue(bvec,V1-1,val,ADD_VALUES,ierr)
                  END IF
               END IF
               IF (V2-1 >= Istart .AND. V2-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                     CALL MatSetValue(Amat,V2-1,V1-1,(MASS_MATRIX(I)+1.)*K12,ADD_VALUES,ierr)
                     CALL MatSetValue(Amat,V2-1,V2-1,(MASS_MATRIX(I)+1.)*K22,ADD_VALUES,ierr)
                     val = PHI_FIELD(V1)*K12+PHI_FIELD(V2)*K22
                     CALL VecSetValue(bvec,V2-1,val,ADD_VALUES,ierr)
                  END IF
               END IF

            END DO
         ELSE IF (DIMS == 2) THEN
            DO I = 1, NCELLS
               V1 = U2D_GRID%CELL_NODES(1,I)
               V2 = U2D_GRID%CELL_NODES(2,I)
               V3 = U2D_GRID%CELL_NODES(3,I)

               !IF ((V1-1 < Istart .OR. V1-1 >= Iend) .AND. &
               !    (V2-1 < Istart .OR. V2-1 >= Iend) .AND. &
               !    (V3-1 < Istart .OR. V3-1 >= Iend)) CYCLE

               IS_UNUSED(V1-1) = .FALSE.; IS_UNUSED(V2-1) = .FALSE.; IS_UNUSED(V3-1) = .FALSE.
               DO J = 1, 3
                  EDGE_PG = U2D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC) THEN
                        IF (J==1) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.; IS_DIRICHLET(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.; IS_DIRICHLET(V3-1) = .TRUE.
                        ELSE
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V3-1) = .TRUE.; IS_DIRICHLET(V1-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN
                        IF (J==1) THEN
                           IS_NEUMANN(V1-1) = .TRUE.; IS_NEUMANN(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           IS_NEUMANN(V2-1) = .TRUE.; IS_NEUMANN(V3-1) = .TRUE.
                        ELSE
                           IS_NEUMANN(V3-1) = .TRUE.; IS_NEUMANN(V1-1) = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            END DO

            !IS_DIRICHLET(0) = .TRUE. ! DBDBDBDBDBDBDBDBDBDBDBDBDBDBDBDDBDBDBDBDBDBDB
            !DIRICHLET(0) = 0.d0

            DO I = 1, NCELLS
               V1 = U2D_GRID%CELL_NODES(1,I)
               V2 = U2D_GRID%CELL_NODES(2,I)
               V3 = U2D_GRID%CELL_NODES(3,I)
               
               !IF ((V1-1 < Istart .OR. V1-1 >= Iend) .AND. &
               !    (V2-1 < Istart .OR. V2-1 >= Iend) .AND. &
               !    (V3-1 < Istart .OR. V3-1 >= Iend)) CYCLE

               AREA = U2D_GRID%CELL_AREAS(I)
               X1 = U2D_GRID%NODE_COORDS(1, V1)
               X2 = U2D_GRID%NODE_COORDS(1, V2)
               X3 = U2D_GRID%NODE_COORDS(1, V3)
               Y1 = U2D_GRID%NODE_COORDS(2, V1)
               Y2 = U2D_GRID%NODE_COORDS(2, V2)
               Y3 = U2D_GRID%NODE_COORDS(2, V3)
               K11 = 0.25*((Y2-Y3)**2 + (X2-X3)**2)/AREA
               K22 = 0.25*((Y1-Y3)**2 + (X1-X3)**2)/AREA
               K33 = 0.25*((Y2-Y1)**2 + (X2-X1)**2)/AREA
               K12 =-0.25*((Y2-Y3)*(Y1-Y3) + (X2-X3)*(X1-X3))/AREA
               K23 = 0.25*((Y1-Y3)*(Y2-Y1) + (X1-X3)*(X2-X1))/AREA
               K13 =-0.25*((Y2-Y3)*(Y2-Y1) + (X2-X3)*(X2-X1))/AREA
               K11TILDE = K11*(Y1+Y2+Y3)/3.
               K22TILDE = K22*(Y1+Y2+Y3)/3.
               K33TILDE = K33*(Y1+Y2+Y3)/3.
               K12TILDE = K12*(Y1+Y2+Y3)/3.
               K23TILDE = K23*(Y1+Y2+Y3)/3.
               K13TILDE = K13*(Y1+Y2+Y3)/3.

               ! We need to ADD to a sparse matrix entry.
               IF (V1-1 >= Istart .AND. V1-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(V1-1)) THEN
                     IF (AXI) THEN
                        CALL MatSetValue(Amat,V1-1,V1-1,K11TILDE + MASS_MATRIX(I)*K11,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V1-1,V2-1,K12TILDE + MASS_MATRIX(I)*K12,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V1-1,V3-1,K13TILDE + MASS_MATRIX(I)*K13,ADD_VALUES,ierr)
                        val = PHI_FIELD(V1-1)*K11TILDE+PHI_FIELD(V2-1)*K12TILDE+PHI_FIELD(V3-1)*K13TILDE
                        CALL VecSetValue(bvec,V1-1,val,ADD_VALUES,ierr)
                     ELSE
                        CALL MatSetValue(Amat,V1-1,V1-1,(MASS_MATRIX(I)+1.)*K11,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V1-1,V2-1,(MASS_MATRIX(I)+1.)*K12,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V1-1,V3-1,(MASS_MATRIX(I)+1.)*K13,ADD_VALUES,ierr)
                        val = PHI_FIELD(V1)*K11+PHI_FIELD(V2)*K12+PHI_FIELD(V3)*K13
                        CALL VecSetValue(bvec,V1-1,val,ADD_VALUES,ierr)
                     END IF
                  END IF
               END IF
               IF (V2-1 >= Istart .AND. V2-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(V2-1)) THEN
                     IF (AXI) THEN
                        CALL MatSetValue(Amat,V2-1,V1-1,K12TILDE + MASS_MATRIX(I)*K12,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V2-1,V3-1,K23TILDE + MASS_MATRIX(I)*K23,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V2-1,V2-1,K22TILDE + MASS_MATRIX(I)*K22,ADD_VALUES,ierr)
                        val = PHI_FIELD(V1)*K12TILDE+PHI_FIELD(V2)*K22TILDE+PHI_FIELD(V3)*K23TILDE
                        CALL VecSetValue(bvec,V2-1,val,ADD_VALUES,ierr)
                     ELSE
                        CALL MatSetValue(Amat,V2-1,V1-1,(MASS_MATRIX(I)+1.)*K12,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V2-1,V3-1,(MASS_MATRIX(I)+1.)*K23,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V2-1,V2-1,(MASS_MATRIX(I)+1.)*K22,ADD_VALUES,ierr)
                        val = PHI_FIELD(V1)*K12+PHI_FIELD(V2)*K22+PHI_FIELD(V3)*K23
                        CALL VecSetValue(bvec,V2-1,val,ADD_VALUES,ierr)
                     END IF
                  END IF
               END IF
               IF (V3-1 >= Istart .AND. V3-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(V3-1)) THEN
                     IF (AXI) THEN
                        CALL MatSetValue(Amat,V3-1,V1-1,K13TILDE + MASS_MATRIX(I)*K13,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V3-1,V2-1,K23TILDE + MASS_MATRIX(I)*K23,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V3-1,V3-1,K33TILDE + MASS_MATRIX(I)*K33,ADD_VALUES,ierr)
                        val = PHI_FIELD(V1)*K13TILDE+PHI_FIELD(V2)*K23TILDE+PHI_FIELD(V3)*K33TILDE
                        CALL VecSetValue(bvec,V3-1,val,ADD_VALUES,ierr)
                     ELSE

                        CALL MatSetValue(Amat,V3-1,V1-1,(MASS_MATRIX(I)+1.)*K13,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V3-1,V2-1,(MASS_MATRIX(I)+1.)*K23,ADD_VALUES,ierr)
                        CALL MatSetValue(Amat,V3-1,V3-1,(MASS_MATRIX(I)+1.)*K33,ADD_VALUES,ierr)
                        val = PHI_FIELD(V1)*K13+PHI_FIELD(V2)*K23+PHI_FIELD(V3)*K33
                        CALL VecSetValue(bvec,V3-1,val,ADD_VALUES,ierr)
                     END IF
                  END IF
               END IF
            ! Neumann part has to be included only if the derivative changes in time.
            !    DO J = 1, 3
            !       EDGE_PG = U2D_GRID%CELL_EDGES_PG(J, I)
            !       IF (EDGE_PG == -1) CYCLE
            !       IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN

            !          IF (J==1) THEN
            !             EDGELENGTH = SQRT((X2-X1)**2 + (Y2-Y1)**2)
            !             IF (.NOT. IS_DIRICHLET(V1-1)) THEN
            !                NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
            !             END IF
            !             IF (.NOT. IS_DIRICHLET(V2-1)) THEN
            !                NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
            !             END IF
            !          ELSE IF (J==2) THEN
            !             EDGELENGTH = SQRT((X3-X2)**2 + (Y3-Y2)**2)
            !             IF (.NOT. IS_DIRICHLET(V2-1)) THEN
            !                NEUMANN(V2-1) = NEUMANN(V2-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
            !             END IF
            !             IF (.NOT. IS_DIRICHLET(V3-1)) THEN
            !                NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
            !             END IF
            !          ELSE
            !             EDGELENGTH = SQRT((X1-X3)**2 + (Y1-Y3)**2)
            !             IF (.NOT. IS_DIRICHLET(V1-1)) THEN
            !                NEUMANN(V1-1) = NEUMANN(V1-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
            !             END IF
            !             IF (.NOT. IS_DIRICHLET(V3-1)) THEN
            !                NEUMANN(V3-1) = NEUMANN(V3-1) + GRID_BC(EDGE_PG)%WALL_EFIELD * 0.5*EDGELENGTH
            !             END IF
            !          END IF

            !       END IF
            !    END DO

            END DO
         ELSE IF (DIMS == 3) THEN

            DO I = 1, NCELLS
               V1 = U3D_GRID%CELL_NODES(1,I)
               V2 = U3D_GRID%CELL_NODES(2,I)
               V3 = U3D_GRID%CELL_NODES(3,I)
               V4 = U3D_GRID%CELL_NODES(4,I)
               IS_UNUSED(V1-1) = .FALSE.; IS_UNUSED(V2-1) = .FALSE.
               IS_UNUSED(V3-1) = .FALSE.; IS_UNUSED(V4-1) = .FALSE.

               DO J = 1, 4
                  EDGE_PG = U3D_GRID%CELL_FACES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC) THEN
                        IF (J==1) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                           IS_DIRICHLET(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V4-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V2-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                        ELSE IF (J == 3) THEN
                           DIRICHLET(V2-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V4-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                        ELSE
                           DIRICHLET(V1-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V4-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           DIRICHLET(V3-1) = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                        END IF
                     END IF

                     IF (GRID_BC(EDGE_PG)%FIELD_BC == NEUMANN_BC) THEN
                        IF (J==1) THEN
                           IS_NEUMANN(V1-1) = .TRUE.
                           IS_NEUMANN(V3-1) = .TRUE.
                           IS_NEUMANN(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           IS_NEUMANN(V1-1) = .TRUE.
                           IS_NEUMANN(V2-1) = .TRUE.
                           IS_NEUMANN(V4-1) = .TRUE.
                        ELSE IF (J==3) THEN
                           IS_NEUMANN(V2-1) = .TRUE.
                           IS_NEUMANN(V3-1) = .TRUE.
                           IS_NEUMANN(V4-1) = .TRUE.
                        ELSE
                           IS_NEUMANN(V1-1) = .TRUE.
                           IS_NEUMANN(V4-1) = .TRUE.
                           IS_NEUMANN(V3-1) = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            END DO

            !IS_DIRICHLET(0) = .TRUE.    ! DBDBDBDBDBDBDBDBDBDBDBDBDBDBDBDDBDBDBDBDBDBDB
            !DIRICHLET(0) = 0.d0
            DO I = 1, NCELLS

               IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 2) THEN
                  VOLUME = U2D_GRID%CELL_VOLUMES(I)
               ELSE IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 3) THEN
                  VOLUME = U3D_GRID%CELL_VOLUMES(I)
               END IF

               DO P = 1, 4
                  VP = U3D_GRID%CELL_NODES(P,I) - 1
                  IF (VP >= Istart .AND. VP < Iend) THEN
                     IF (.NOT. IS_DIRICHLET(VP)) THEN
                        DO Q = 1, 4
                           VQ = U3D_GRID%CELL_NODES(Q,I) - 1
                           KIJ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                                       + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                                       + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I))
                           CALL MatSetValue(Amat,VP,VQ,(MASS_MATRIX(I)+1.)*KIJ,ADD_VALUES,ierr)
                           val = PHI_FIELD(VQ+1)*KIJ
                           CALL VecSetValue(bvec,VP,val,ADD_VALUES,ierr)
                        END DO
                     END IF
                  END IF
               END DO
            
            END DO

         END IF

         DO I = Istart, Iend-1
            IF (IS_UNUSED(I)) THEN
               !CALL MatSetValue(Amat,I,I,1.d0,ADD_VALUES,ierr)
               IS_DIRICHLET(I) = .TRUE.
               DIRICHLET(I) = 0.d0
            ELSE IF (.NOT. IS_DIRICHLET(I) ) THEN
               val = 0.5/EPS0*J_FIELD(I)
               CALL VecSetValue(bvec,I,val,ADD_VALUES,ierr)
            END IF
         END DO
         DEALLOCATE(IS_UNUSED)

      ELSE
         CALL ERROR_ABORT('Semi-implicit with cartesian grid not implemented!')
      END IF


      CALL MatAssemblyBegin(Amat,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Amat,MAT_FLUSH_ASSEMBLY,ierr)

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) THEN
            CALL MatSetValue(Amat,I,I,1.d0,INSERT_VALUES,ierr)

            val = DIRICHLET(I)
            CALL VecSetValue(bvec,I,val,ADD_VALUES,ierr)
         ELSE IF (IS_NEUMANN(I)) THEN
            val = NEUMANN(I)
            CALL VecSetValue(bvec,I,val,ADD_VALUES,ierr)
         END IF
      END DO

      CALL MatAssemblyBegin(Amat,MAT_FINAL_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Amat,MAT_FINAL_ASSEMBLY,ierr)
      CALL VecAssemblyBegin(bvec,ierr)
      CALL VecAssemblyEnd(bvec,ierr)

   END SUBROUTINE ASSEMBLE_AMPERE


   SUBROUTINE DEPOSIT_CURRENT
      
      IMPLICIT NONE

      INTEGER :: JP, IC

      REAL(KIND=8) :: CHARGE, SPWT
      REAL(KIND=8) :: AREA
      INTEGER :: V1, V2, V3, SIZE, SIZEC, P, VP
      REAL(KIND=8) :: DPSI1DX, DPSI2DX, DPSI3DX, DPSI1DY, DPSI2DY, DPSI3DY


      IF (GRID_TYPE == UNSTRUCTURED) THEN
         SIZE = NNODES
         SIZEC = NCELLS
      ELSE
         CALL ERROR_ABORT('Not implemented.')
      END IF

      IF (.NOT. ALLOCATED(J_FIELD)) ALLOCATE(J_FIELD(0:SIZE-1))
      J_FIELD = 0.d0
      IF (.NOT. ALLOCATED(MASS_MATRIX)) ALLOCATE(MASS_MATRIX(SIZEC))
      MASS_MATRIX = 0.d0

      DO JP = 1, NP_PROC
         CHARGE = SPECIES(particles(JP)%S_ID)%CHARGE
         SPWT = SPECIES(particles(JP)%S_ID)%SPWT
         IF (ABS(CHARGE) .LT. 1.d-6) CYCLE

         IF (GRID_TYPE == UNSTRUCTURED) THEN
            IC = particles(JP)%IC

            IF (DIMS == 1) THEN

               V1 = U1D_GRID%CELL_NODES(1,IC)
               V2 = U1D_GRID%CELL_NODES(2,IC)

               DPSI1DX = U1D_GRID%BASIS_COEFFS(1,1,IC)
               DPSI2DX = U1D_GRID%BASIS_COEFFS(1,2,IC)
               
               J_FIELD(V1-1) = J_FIELD(V1-1) &
               + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI1DX)/(YMAX-YMIN)/(ZMAX-ZMIN)*particles(JP)%DTRIM
               J_FIELD(V2-1) = J_FIELD(V2-1) &
               + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI2DX)/(YMAX-YMIN)/(ZMAX-ZMIN)*particles(JP)%DTRIM
              
               MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*particles(JP)%DTRIM/EPS0/U1D_GRID%CELL_VOLUMES(IC)*FNUM*SPWT &
                                 * (QE*CHARGE)**2/SPECIES(particles(JP)%S_ID)%MOLECULAR_MASS

            ELSE IF (DIMS == 2) THEN
               
               AREA = U2D_GRID%CELL_AREAS(IC)

               V1 = U2D_GRID%CELL_NODES(1,IC)
               V2 = U2D_GRID%CELL_NODES(2,IC)
               V3 = U2D_GRID%CELL_NODES(3,IC)            

               DPSI1DX = U2D_GRID%BASIS_COEFFS(1,1,IC)
               DPSI2DX = U2D_GRID%BASIS_COEFFS(1,2,IC)
               DPSI3DX = U2D_GRID%BASIS_COEFFS(1,3,IC)
               DPSI1DY = U2D_GRID%BASIS_COEFFS(2,1,IC)
               DPSI2DY = U2D_GRID%BASIS_COEFFS(2,2,IC)
               DPSI3DY = U2D_GRID%BASIS_COEFFS(2,3,IC)
               
               IF (AXI) THEN
                  J_FIELD(V1-1) = J_FIELD(V1-1) &
                  + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI1DX + particles(JP)%VY*DPSI1DY)/(ZMAX-ZMIN)*particles(JP)%DTRIM
                  J_FIELD(V2-1) = J_FIELD(V2-1) &
                  + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI2DX + particles(JP)%VY*DPSI2DY)/(ZMAX-ZMIN)*particles(JP)%DTRIM
                  J_FIELD(V3-1) = J_FIELD(V3-1) &
                  + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI3DX + particles(JP)%VY*DPSI3DY)/(ZMAX-ZMIN)*particles(JP)%DTRIM

                  MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*particles(JP)%DTRIM/EPS0/AREA/(ZMAX-ZMIN)*FNUM*SPWT &
                                    * (QE*CHARGE)**2/SPECIES(particles(JP)%S_ID)%MOLECULAR_MASS
               ELSE
                  J_FIELD(V1-1) = J_FIELD(V1-1) &
                  + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI1DX + particles(JP)%VY*DPSI1DY)/(ZMAX-ZMIN)*particles(JP)%DTRIM
                  J_FIELD(V2-1) = J_FIELD(V2-1) &
                  + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI2DX + particles(JP)%VY*DPSI2DY)/(ZMAX-ZMIN)*particles(JP)%DTRIM
                  J_FIELD(V3-1) = J_FIELD(V3-1) &
                  + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*DPSI3DX + particles(JP)%VY*DPSI3DY)/(ZMAX-ZMIN)*particles(JP)%DTRIM

                  MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*particles(JP)%DTRIM/EPS0/AREA/(ZMAX-ZMIN)*FNUM*SPWT &
                                    * (QE*CHARGE)**2/SPECIES(particles(JP)%S_ID)%MOLECULAR_MASS
               END IF

            ELSE IF (DIMS == 3) THEN
               
               DO P = 1, 4
                  VP = U3D_GRID%CELL_NODES(P,IC) - 1
                  J_FIELD(VP) = J_FIELD(VP) + FNUM*SPWT*QE*CHARGE*(particles(JP)%VX*U3D_GRID%BASIS_COEFFS(1,P,IC) &
                                                                 + particles(JP)%VY*U3D_GRID%BASIS_COEFFS(2,P,IC) &
                                                                 + particles(JP)%VZ*U3D_GRID%BASIS_COEFFS(3,P,IC)) &
                                                                 * particles(JP)%DTRIM
               END DO
               MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*particles(JP)%DTRIM/EPS0/U3D_GRID%CELL_VOLUMES(IC)*FNUM*SPWT &
                                    * (QE*CHARGE)**2/SPECIES(particles(JP)%S_ID)%MOLECULAR_MASS

            END IF
         ELSE

            CALL ERROR_ABORT('Not implemented.')

         END IF
      END DO


      IF (PROC_ID .EQ. 0) THEN
         CALL MPI_REDUCE(MPI_IN_PLACE, J_FIELD, SIZE, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      ELSE
         CALL MPI_REDUCE(J_FIELD,      J_FIELD, SIZE, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      END IF

      CALL MPI_BCAST(J_FIELD, SIZE, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

      IF (PROC_ID .EQ. 0) THEN
         CALL MPI_REDUCE(MPI_IN_PLACE, MASS_MATRIX, SIZEC, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      ELSE
         CALL MPI_REDUCE(MASS_MATRIX,  MASS_MATRIX, SIZEC, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      END IF

      CALL MPI_BCAST(MASS_MATRIX, SIZEC, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

   END SUBROUTINE DEPOSIT_CURRENT


   SUBROUTINE SOLVE_AMPERE

      IMPLICIT NONE

      CALL KSPCreate(PETSC_COMM_WORLD,ksp,ierr)
      CALL KSPSetOperators(ksp,Amat,Amat,ierr)

      !CALL KSPSetTolerances(ksp,1.d-11,1.d-11,PETSC_DEFAULT_REAL,PETSC_DEFAULT_INTEGER,ierr)

      CALL KSPSolve(ksp,bvec,xvec,ierr)
      
      CALL KSPGetConvergedReason(ksp,reason,ierr)
      IF (MOD(tID, STATS_EVERY) .EQ. 0 .AND. PROC_ID == 0) WRITE(*,*) 'KSPConvergedReason = ', reason
      
      CALL VecScatterCreateToAll(xvec,ctx,X_SEQ,ierr)
      CALL VecScatterBegin(ctx,xvec,X_SEQ,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,xvec,X_SEQ,INSERT_VALUES,SCATTER_FORWARD,ierr)

      CALL VecGetArrayRead(X_SEQ,PHI_FIELD_TEMP,ierr)
      DEALLOCATE(PHIBAR_FIELD)
      ALLOCATE(PHIBAR_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(X_SEQ,PHI_FIELD_TEMP,ierr)

      PHI_FIELD = 2*PHIBAR_FIELD-PHI_FIELD

      CALL KSPDestroy(ksp,ierr)

   END SUBROUTINE SOLVE_AMPERE





   SUBROUTINE APPLY_POTENTIAL(JP, PHI)

      IMPLICIT NONE

      REAL(KIND=8), INTENT(OUT) :: PHI
      INTEGER, INTENT(IN) :: JP
      REAL(KIND=8), DIMENSION(4) :: WEIGHTS
      INTEGER, DIMENSION(4) :: INDICES, INDI, INDJ
      INTEGER :: IC, VI, I
      REAL(KIND=8) :: XP, YP, ZP, PSII

      
      IF (GRID_TYPE == UNSTRUCTURED) THEN
         IF (DIMS == 1) THEN

            IC = particles(JP)%IC

            XP = particles(JP)%X

            PHI = 0.d0
            DO I = 1, 2
               VI = U1D_GRID%CELL_NODES(I,IC)
               PSII = XP*U1D_GRID%BASIS_COEFFS(1,I,IC) + U1D_GRID%BASIS_COEFFS(2,I,IC)
               PHI = PHI + PSII*PHI_FIELD(VI)
            END DO

         ELSE IF (DIMS == 2) THEN

            IC = particles(JP)%IC

            XP = particles(JP)%X
            YP = particles(JP)%Y

            PHI = 0.d0
            DO I = 1, 3
               VI = U2D_GRID%CELL_NODES(I,IC)
               PSII = XP*U2D_GRID%BASIS_COEFFS(1,I,IC) + YP*U2D_GRID%BASIS_COEFFS(2,I,IC) + U2D_GRID%BASIS_COEFFS(3,I,IC)
               PHI = PHI + PSII*PHI_FIELD(VI)
            END DO

         ELSE IF (DIMS == 3) THEN

            IC = particles(JP)%IC

            XP = particles(JP)%X
            YP = particles(JP)%Y
            ZP = particles(JP)%Z

            PHI = 0.d0
            DO I = 1, 4
               VI = U3D_GRID%CELL_NODES(I,IC)
               PSII = XP*U3D_GRID%BASIS_COEFFS(1,I,IC) &
                    + YP*U3D_GRID%BASIS_COEFFS(2,I,IC) &
                    + ZP*U3D_GRID%BASIS_COEFFS(3,I,IC) &
                       + U3D_GRID%BASIS_COEFFS(4,I,IC)
               PHI = PHI + PSII*PHI_FIELD(VI)
            END DO

         END IF
      ELSE
         IF (DIMS == 2) THEN
            CALL COMPUTE_WEIGHTS(JP, WEIGHTS, INDICES, INDI, INDJ)
            PHI = WEIGHTS(1)*PHI_FIELD(INDICES(1)+1) + &
                  WEIGHTS(2)*PHI_FIELD(INDICES(2)+1) + &
                  WEIGHTS(3)*PHI_FIELD(INDICES(3)+1) + &
                  WEIGHTS(4)*PHI_FIELD(INDICES(4)+1)
         ELSE
            CALL COMPUTE_WEIGHTS(JP, WEIGHTS, INDICES, INDI, INDJ)
            PHI = WEIGHTS(1)*PHI_FIELD(INDICES(1)+1) + &
                  WEIGHTS(2)*PHI_FIELD(INDICES(2)+1)
         END IF
      END IF
      
   END SUBROUTINE APPLY_POTENTIAL




   SUBROUTINE COMPUTE_B_FIELD_FROM_SOLENOIDS()

      IMPLICIT NONE

      REAL(KIND=8) :: DTHETA, THETA, WIRER, WIREZ, DIST
      REAL(KIND=8), DIMENSION(3) :: POINT, DL, RPRIME
      INTEGER :: ICOIL, IMAG, IN, IX, IY, ITHETA, NTHETA

      NTHETA = 100

      DTHETA = 2*PI/REAL(NTHETA)

      IF (GRID_TYPE == UNSTRUCTURED) THEN

         DO ICOIL = 1, N_SOLENOIDS
            DO IN = 1, U2D_GRID%NUM_NODES
               POINT = U2D_GRID%NODE_COORDS(:, IN)
               DO IX = 1, SOLENOIDS(ICOIL)%N_WIRES_X
                  
                  IF (SOLENOIDS(ICOIL)%N_WIRES_X == 1) THEN
                     WIREZ = SOLENOIDS(ICOIL)%X1
                  ELSE
                     WIREZ = SOLENOIDS(ICOIL)%X1 + (SOLENOIDS(ICOIL)%X2-SOLENOIDS(ICOIL)%X1)/ &
                     REAL(SOLENOIDS(ICOIL)%N_WIRES_X-1)*REAL(IX-1)
                  END IF

                  DO IY = 1, SOLENOIDS(ICOIL)%N_WIRES_Y
                     
                     IF (SOLENOIDS(ICOIL)%N_WIRES_Y == 1) THEN
                        WIRER = SOLENOIDS(ICOIL)%Y1
                     ELSE
                        WIRER = SOLENOIDS(ICOIL)%Y1 + (SOLENOIDS(ICOIL)%Y2-SOLENOIDS(ICOIL)%Y1)/ &
                        REAL(SOLENOIDS(ICOIL)%N_WIRES_Y-1)*REAL(IY-1)
                     END IF

                     DO ITHETA = 1, NTHETA
                        
                        THETA = 2*PI/REAL(NTHETA)*REAL(ITHETA-1)
                        
                        DL(1) =  0.d0
                        DL(2) = -WIRER*SIN(THETA)*DTHETA
                        DL(3) =  WIRER*COS(THETA)*DTHETA
                        
                        RPRIME(1) = POINT(1) - WIREZ
                        RPRIME(2) = POINT(2) - WIRER*COS(THETA)
                        RPRIME(3) = POINT(3) - WIRER*SIN(THETA)
                        
                        B_FIELD(:, 1, IN) = B_FIELD(:, 1, IN) + SOLENOIDS(ICOIL)%WIRE_CURRENT*MU0/(4*PI)*CROSS(DL, RPRIME) / &
                        (RPRIME(1)*RPRIME(1) + RPRIME(2)*RPRIME(2) + RPRIME(3)*RPRIME(3))**1.5
                     
                     END DO
                  END DO
               END DO
            END DO
         END DO


         DO IMAG = 1, N_MAGNETS
            WIRER = 0.5*(MAGNETS(IMAG)%Y1+MAGNETS(IMAG)%Y2)
            WIREZ = 0.5*(MAGNETS(IMAG)%X1+MAGNETS(IMAG)%X2)
            DO IN = 1, U2D_GRID%NUM_NODES
               POINT = U2D_GRID%NODE_COORDS(:, IN)
               
               IF (POINT(1) > MAGNETS(IMAG)%X1 .AND. POINT(1) < MAGNETS(IMAG)%X2 &
                .AND. POINT(2) > MAGNETS(IMAG)%Y1 .AND. POINT(2) < MAGNETS(IMAG)%Y2) CYCLE

               DO ITHETA = 1, NTHETA
                  
                  THETA = 2*PI/REAL(NTHETA)*REAL(ITHETA-1)
                  
                  DL(1) = 1.d0
                  DL(2) = 0.d0
                  DL(3) = 0.d0
                  
                  RPRIME(1) = POINT(1) - WIREZ
                  RPRIME(2) = POINT(2) - WIRER*COS(THETA)
                  RPRIME(3) = POINT(3) - WIRER*SIN(THETA)

                  DIST = NORM2(RPRIME)
                  
                  B_FIELD(:, 1, IN) = B_FIELD(:, 1, IN) + MAGNETS(IMAG)%STRENGTH*MU0/(4*PI)* & 
                  (3.0*DOT(DL, RPRIME)*RPRIME - DL*DIST**2) / DIST**5
               
               END DO
            END DO
         END DO

      ELSE IF (N_SOLENOIDS > 0 .OR. N_MAGNETS > 0) THEN
         CALL ERROR_ABORT('Error! B field from solenoids is only implemented for unstructured grids!')
      END IF

   END SUBROUTINE COMPUTE_B_FIELD_FROM_SOLENOIDS



   ! Reminder of JACOBIAN_TYPE:
   ! 0 --> Jacobian containing only the FEM-related derivatives (from Poisson's equation and boundary conditions.), no particle term.
   ! 1 --> Exact Jacobian from following all particles and taking all partial derivatives
   ! 2 --> Approximate Jacobian neglecting d(Dt) terms
   ! 3 --> ECSIM-like mass matrices. Accumulation is done with particles before advection
   ! 4 --> ECSIM-like mass matrices. Accumulation is done with particles after advection
   ! 5 --> The Chacon suggested one. Particle moments taken before advection. Requires a matrix inversion that at the moment does not work.
   ! 6 --> Boltzmann's relation (with fixed density and temperature), currently not working.


   SUBROUTINE SOLVE_POISSON_FULLY_IMPLICIT

      LOGICAL :: SET_SOLVEC_TO_ZERO = .FALSE.
      PetscScalar, POINTER :: solvec_l(:)
      PetscBool :: flg

      CALL SNESCreate(PETSC_COMM_WORLD,snes,ierr)
      !CALL SNESSetType(snes, SNESNEWTONLS ,ierr) ! defalut
      !CALL SNESGetLineSearch(snes,linesearch,ierr)
      !CALL SNESLineSearchSetType(linesearch,SNESLINESEARCHBT,ierr)
      !CALL SNESLineSearchSetOrder(linesearch,SNES_LINESEARCH_ORDER_QUADRATIC,ierr)

      CALL VecCreate(PETSC_COMM_WORLD,rvec,ierr)
      CALL VecSetSizes(rvec,PETSC_DECIDE,NNODES,ierr)
      CALL VecSetFromOptions(rvec, ierr)
      CALL VecDuplicate(rvec, solvec, ierr)


      IF (RESIDUAL_AND_JACOBIAN_COMBINED) THEN
         CALL SNESSetFunction(snes,rvec,FormFunctionAndJacobian,0,ierr) ! Function and Jacobian computed together
      ELSE
         CALL SNESSetFunction(snes,rvec,FormFunction,0,ierr) ! Function and Jacobian computed separately
      END IF



      !CALL MatSetOption(Jmat,MAT_SPD,PETSC_TRUE,ierr)
      !CALL MatMPIAIJSetPreallocation(Jmat,30,PETSC_NULL_INTEGER_ARRAY,30,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
      !CALL MatSetFromOptions(Jmat,ierr)
      !CALL MatSetUp(Jmat,ierr)

      !CALL MatCreate(PETSC_COMM_WORLD,Jmfmat,ierr)
      !CALL MatSetSizes(Jmfmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
      !CALL MatSetType(Jmfmat,MATSHELL,ierr)
      !CALL MatSetUp(Jmfmat,ierr)


      CALL MatCreate(PETSC_COMM_WORLD,Jmat,ierr)
      CALL MatSetSizes(Jmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
      CALL MatSetType(Jmat, MATMPIAIJ, ierr)

      CALL MatCreate(PETSC_COMM_WORLD,Pmat,ierr)
      CALL MatSetSizes(Pmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
      CALL MatSetType(Pmat, MATMPIAIJ, ierr)

      IF (RESIDUAL_AND_JACOBIAN_COMBINED) THEN
         CALL SNESSetJacobian(snes,Jmat,Jmat,PETSC_NULL_FUNCTION,0,ierr)   ! Use this for the combined computation of residual and Jacobian.
      ELSE
         flg  = PETSC_FALSE
         CALL PetscOptionsHasName(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER,"-snes_mf_operator",flg,ierr)
         IF (flg) THEN  ! We want only the preconditioner to be filled. The Jacobian is computed from finite differencing.
            CALL SNESSetJacobian(snes,Jmat,Pmat,FormJacobian,0,ierr) ! The expensive but safe one. Jacobian computed independently.
         ELSE
            CALL SNESSetJacobian(snes,Jmat,Jmat,FormJacobian,0,ierr) ! The expensive but safe one. Jacobian computed independently.
         END IF
      END IF


      !abstol = 1.d-5
      !rtol = 1.d-5
      !stol = 1.d0
      !maxit = 10000 !10
      !maxf = 10000 !30
      !CALL SNESSetTolerances(snes, abstol, rtol, stol, maxit, maxf, ierr)
      !CALL SNESSetTolerances(snes, PETSC_DEFAULT_REAL, PETSC_DEFAULT_REAL, PETSC_DEFAULT_REAL, maxit, maxf, ierr)
      !CALL SNESSetTolerances(snes, PETSC_DEFAULT_REAL, SNES_RTOL, PETSC_DEFAULT_REAL, maxit, maxf, ierr)

      !CALL SNESGetKSP(snes,kspnk,ierr)
      !CALL KSPGetPC(kspnk,pcnk,ierr)
      !CALL PCSetType(pcnk,PCLU,ierr)

      !CALL KSPSetTolerances(kspnk,PETSC_DEFAULT_REAL,1.d-3,PETSC_DEFAULT_REAL,PETSC_DEFAULT_INTEGER,ierr)
      !CALL KSPSetTolerances(ksp,1.e-4,PETSC_DEFAULT_REAL,PETSC_DEFAULT_REAL,20,ierr)

      CALL SNESSetFromOptions(snes,ierr)


      !  Note: The user should initialize the vector, x, with the initial guess
      !  for the nonlinear solver prior to calling SNESSolve().  In particular,
      !  to employ an initial guess of zero, the user should explicitly set
      !  this vector to zero by calling VecSet().

      IF (SET_SOLVEC_TO_ZERO) THEN
         CALL VecSet(solvec,0.d0,ierr)
      ELSE
         CALL VecGetOwnershipRange(solvec,Istart,Iend,ierr)
         CALL VecGetArray(solvec,solvec_l,ierr)
         solvec_l = PHI_FIELD(Istart+1:Iend)
         CALL VecRestoreArray(solvec,solvec_l,ierr)
      END IF
      
      ! Test the jacobian
      !CALL MatCreate(PETSC_COMM_WORLD,testJ,ierr)
      !CALL MatSetSizes(testJ,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
      !CALL MatSetFromOptions(testJ,ierr)
      !CALL MatSetUp(testJ,ierr)
      !CALL SNESComputeJacobianDefault(snes,solvec,testJ,testJ,ierr)
      !CALL MatView(testJ,PETSC_VIEWER_STDOUT_WORLD,ierr)

      IF (JACOBIAN_TYPE == 3) CALL COMPUTE_MASS_MATRICES(particles)
      IF (JACOBIAN_TYPE == 5) CALL COMPUTE_DENSITY_TEMPERATURE(particles)

      CALL SNESSolve(snes,PETSC_NULL_VEC,solvec,ierr)
      CALL SNESGetConvergedReason(snes,snesreason,ierr)
      IF (MOD(tID, STATS_EVERY) .EQ. 0 .AND. PROC_ID == 0)  WRITE(*,*) 'SNESConvergedReason = ', snesreason
      !CALL VecView(solvec,PETSC_VIEWER_STDOUT_WORLD,ierr)
      !IF (PROC_ID == 0) WRITE(*,*) 'PHI_FIELD was: ', PHI_FIELD

      CALL VecScatterCreateToAll(solvec,ctx,solvec_seq,ierr)
      CALL VecScatterBegin(ctx,solvec,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,solvec,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterDestroy(ctx, ierr)

      CALL VecGetArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHIBAR_FIELD)) DEALLOCATE(PHIBAR_FIELD)
      ALLOCATE(PHIBAR_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)

      PHI_FIELD = 2.*PHIBAR_FIELD - PHI_FIELD


      ! Cleanup.
      CALL VecDestroy(solvec, ierr)
      CALL VecDestroy(rvec, ierr)
      CALL VecDestroy(solvec_seq,ierr)
      CALL SNESDestroy(snes, ierr)
      CALL MatDestroy(Jmat,ierr)
      CALL MatDestroy(Pmat,ierr)

   END SUBROUTINE SOLVE_POISSON_FULLY_IMPLICIT


   SUBROUTINE FormJacobianVectorProduct(jac, x, y)

      Mat jac
      Vec x, y

      IF (PROC_ID == 0) THEN
         WRITE(*,*) 'FormJacobianVectorProduct Called'
      END IF



   END SUBROUTINE FormJacobianVectorProduct


   SUBROUTINE FormJacobianVectorProduct_old(jac, x, y)


      Mat jac
      Vec x, y
      INTEGER :: I

      INTEGER :: V1, V2, V3
      INTEGER :: P, Q, VP, VQ
      REAL(KIND=8) :: KPQ, VOLUME, AREA, LENGTH

      IF (PROC_ID == 0) THEN
         WRITE(*,*) 'FormJacobianVectorProduct Called'
      END IF

      CALL MatCreate(PETSC_COMM_WORLD,jac,ierr)
      CALL MatSetSizes(jac,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
      CALL MatSetType(jac, MATMPIAIJ, ierr)

      CALL COMPUTE_MASS_MATRICES(particles)

      CALL MatGetOwnershipRange( jac, Istart, Iend, ierr)

      ! Accumulate Jacobian. All this is in principle not needed since we already have Amat.

      IF (DIMS == 1) THEN
         DO I = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 2
               VP = U1D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 2
                        VQ = U1D_GRID%CELL_NODES(Q,I)
                        KPQ = LENGTH*(U1D_GRID%BASIS_COEFFS(1,P,I)*U1D_GRID%BASIS_COEFFS(1,Q,I))

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(jac,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      ELSE IF (DIMS == 2) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,I)
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I) &
                                  + U2D_GRID%BASIS_COEFFS(2,P,I)*U2D_GRID%BASIS_COEFFS(2,Q,I))
                        
                        IF (AXI) THEN
                           V1 = U2D_GRID%CELL_NODES(1,I)
                           V2 = U2D_GRID%CELL_NODES(2,I)
                           V3 = U2D_GRID%CELL_NODES(3,I)  
                           KPQ = KPQ*(U2D_GRID%NODE_COORDS(2, V1) &
                                    + U2D_GRID%NODE_COORDS(2, V2) &
                                    + U2D_GRID%NODE_COORDS(2, V3))/3.
                        END IF

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(jac,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      ELSE IF (DIMS == 3) THEN
         DO I = 1, NCELLS
            VOLUME = U3D_GRID%CELL_VOLUMES(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 4
                        VQ = U3D_GRID%CELL_NODES(Q,I)
                        KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                                    + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                                    + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I))

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(jac,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      END IF

      CALL MatAssemblyBegin(jac,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FLUSH_ASSEMBLY,ierr)

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) CALL MatSetValue(jac,I,I,-2.d0,INSERT_VALUES,ierr)
      END DO

      CALL MatAssemblyBegin(jac,MAT_FINAL_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FINAL_ASSEMBLY,ierr)

      CALL MatMult(jac, x, y, ierr)

   END SUBROUTINE FormJacobianVectorProduct_old


   SUBROUTINE FormFunction(snes,x,f,dummy,ierr_l)

      IMPLICIT NONE

      SNES snes
      Vec x,f
      PetscErrorCode ierr_l
      INTEGER dummy(*)
      PetscScalar, POINTER :: RESIDUAL(:)
      CHARACTER(LEN=512)  :: filename

      REAL(KIND=8) :: X1, X2, X3, Y1, Y2, Y3, K11, K22, K33, K12, K23, K13, AREA
      INTEGER :: V1, V2, V3, I
      INTEGER :: P, Q, VP, VQ
      REAL(KIND=8) :: KPQ, VOLUME, LENGTH

      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE :: part_adv

      !CALL VecView(x,PETSC_VIEWER_STDOUT_WORLD,ierr)

      IF (PROC_ID == 0) THEN
         WRITE(*,*) 'FormFunction Called'
      END IF

      CALL VecScatterCreateToAll(x,ctx,x_seq,ierr)
      CALL VecScatterBegin(ctx,x,x_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,x,x_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterDestroy(ctx, ierr)

      ! CALL VecGetArrayRead(X_SEQ,PHI_FIELD,ierr)
      CALL VecGetArrayRead(x_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHIBAR_FIELD)) DEALLOCATE(PHIBAR_FIELD)
      ALLOCATE(PHIBAR_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(x_seq,PHI_FIELD_TEMP,ierr)
      CALL VecDestroy(x_seq,ierr)

      ! Compute the RHS corresponding to PHIBAR_FIELD
      PHI_FIELD_NEW = 2.*PHIBAR_FIELD - PHI_FIELD

      ALLOCATE(RHS_NEW, SOURCE = RHS)
      RHS_NEW = 0.d0

      IF (DIMS == 1) THEN
         DO I = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
            V1 = U1D_GRID%CELL_NODES(1,I)
            V2 = U1D_GRID%CELL_NODES(2,I)


            K11 = 1.0/LENGTH
            K22 = 1.0/LENGTH
            K12 =-1.0/LENGTH

            RHS_NEW(V1-1) = RHS_NEW(V1-1) + K11*PHI_FIELD_NEW(V1) + K12*PHI_FIELD_NEW(V2)
            RHS_NEW(V2-1) = RHS_NEW(V2-1) + K12*PHI_FIELD_NEW(V1) + K22*PHI_FIELD_NEW(V2)
         END DO
      ELSE IF (DIMS == 2) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            V1 = U2D_GRID%CELL_NODES(1,I)
            V2 = U2D_GRID%CELL_NODES(2,I)
            V3 = U2D_GRID%CELL_NODES(3,I)            
            X1 = U2D_GRID%NODE_COORDS(1, V1)
            X2 = U2D_GRID%NODE_COORDS(1, V2)
            X3 = U2D_GRID%NODE_COORDS(1, V3)
            Y1 = U2D_GRID%NODE_COORDS(2, V1)
            Y2 = U2D_GRID%NODE_COORDS(2, V2)
            Y3 = U2D_GRID%NODE_COORDS(2, V3)
            K11 = 0.25*((Y2-Y3)**2 + (X2-X3)**2)/AREA
            K22 = 0.25*((Y1-Y3)**2 + (X1-X3)**2)/AREA
            K33 = 0.25*((Y2-Y1)**2 + (X2-X1)**2)/AREA
            K12 =-0.25*((Y2-Y3)*(Y1-Y3) + (X2-X3)*(X1-X3))/AREA
            K23 = 0.25*((Y1-Y3)*(Y2-Y1) + (X1-X3)*(X2-X1))/AREA
            K13 =-0.25*((Y2-Y3)*(Y2-Y1) + (X2-X3)*(X2-X1))/AREA
            IF (AXI) THEN
               K11 = K11*(Y1+Y2+Y3)/3.
               K22 = K22*(Y1+Y2+Y3)/3.
               K33 = K33*(Y1+Y2+Y3)/3.
               K12 = K12*(Y1+Y2+Y3)/3.
               K23 = K23*(Y1+Y2+Y3)/3.
               K13 = K13*(Y1+Y2+Y3)/3.
            END IF

            RHS_NEW(V1-1) = RHS_NEW(V1-1) + K11*PHI_FIELD_NEW(V1) + K12*PHI_FIELD_NEW(V2) + K13*PHI_FIELD_NEW(V3)
            RHS_NEW(V2-1) = RHS_NEW(V2-1) + K12*PHI_FIELD_NEW(V1) + K22*PHI_FIELD_NEW(V2) + K23*PHI_FIELD_NEW(V3)
            RHS_NEW(V3-1) = RHS_NEW(V3-1) + K13*PHI_FIELD_NEW(V1) + K23*PHI_FIELD_NEW(V2) + K33*PHI_FIELD_NEW(V3)
         END DO
      ELSE IF (DIMS == 3) THEN
         DO I = 1, NCELLS
            VOLUME = U3D_GRID%CELL_VOLUMES(I)
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,I)
               DO Q = 1, 4
                  VQ = U3D_GRID%CELL_NODES(Q,I)
                  KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                              + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                              + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I))
                  RHS_NEW(VQ-1) = RHS_NEW(VQ-1) + KPQ*PHI_FIELD_NEW(VP)
               END DO
            END DO
         END DO 
      END IF

      DO I = 0, NNODES-1
         IF (IS_DIRICHLET(I)) THEN
            !RHS_NEW(I) = DIRICHLET(I)
            RHS_NEW(I) = PHI_FIELD_NEW(I+1)
         ELSE IF (IS_NEUMANN(I)) THEN
            RHS_NEW(I) = RHS_NEW(I) + NEUMANN(I)
         END IF
      END DO



      CALL COMPUTE_E_FIELD

      !  Advect the particles using the guessed new potential
      IF (ALLOCATED(particles)) ALLOCATE(part_adv, SOURCE = particles)
      CALL TIMER_START(3)
      CALL ADVECT_CN_B(part_adv, .FALSE., .FALSE., Jmat)
      CALL TIMER_STOP(3)
      CALL DEPOSIT_CHARGE(part_adv)
      IF (ALLOCATED(part_adv)) DEALLOCATE(part_adv)

      ! Compute the new potential from the charge distribution
      !CALL SOLVE_POISSON

      ! Compute the residual
      CALL VecGetOwnershipRange(f,Istart,Iend,ierr)

      CALL VecGetArray(f,RESIDUAL,ierr_l)
      RESIDUAL = RHS(Istart:Iend-1) - RHS_NEW(Istart:Iend-1)
      !RESIDUAL = PHI_FIELD(Istart+1:Iend) + PHI_FIELD_OLD(Istart+1:Iend) - 2.*PHIBAR_FIELD(Istart+1:Iend)
      CALL VecRestoreArray(f,RESIDUAL,ierr_l)


      CALL VecNorm(f,NORM_2,norm,ierr)
      IF (PROC_ID == 0) THEN
         !WRITE(*,*) ' PHI_FIELD = ', PHI_FIELD
         WRITE(*,*) '||RESIDUAL|| = ', norm !, ' with potential ', PHIBAR_FIELD

         WRITE(filename, "(A,A)") TRIM(ADJUSTL(RESIDUAL_SAVE_PATH)), "residuals" ! Compose filename   
         OPEN(66331, FILE=filename, POSITION='append', STATUS='unknown', ACTION='write')
         WRITE(66331,*) tID, norm
         CLOSE(66331)
      END IF

      DEALLOCATE(RHS_NEW)

   END SUBROUTINE FormFunction



   SUBROUTINE FormJacobian(snes,x,jactofill,precond,dummy,ierr_l)

      IMPLICIT NONE

      SNES snes
      Vec x
      Mat  jac, prec, jactofill, precond
      PetscErrorCode ierr_l
      PetscBool      flg
      INTEGER dummy(*)
      INTEGER I

      REAL(KIND=8) :: AREA
      INTEGER :: V1, V2, V3
      INTEGER :: P, Q, VP, VQ
      REAL(KIND=8) :: KPQ, VOLUME, VALUETOADD, LENGTH
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE :: part_adv
      REAL(KIND=8) :: MPQ, FACTOR1, FACTOR2
      INTEGER :: ELECTRON_S_ID

      IF (PROC_ID == 0) THEN
         WRITE(*,*) 'FormJacobian Called'
      END IF


      flg  = PETSC_FALSE
      CALL PetscOptionsHasName(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER,"-snes_mf_operator",flg,ierr)
      IF (flg) THEN  ! We want only the preconditioner to be filled. The Jacobian is computed from finite differencing.
         jac  = precond
         prec = jactofill
      ELSE ! We want the Jacobian to be filled. The preconditioner should be identically filled.
         jac  = jactofill
         prec = precond
      END IF

      CALL MatMPIAIJSetPreallocation(jac,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
      CALL MatSetFromOptions(jac,ierr)
      CALL MatSetUp(jac,ierr)


      !CALL MatConvert(Amat,MATSAME,MAT_INITIAL_MATRIX,jac,ierr)
      !mult = -2.d0
      !CALL MatScale(jac,mult,ierr)
      CALL MatZeroEntries(jac,ierr)
      !CALL MatAssemblyBegin(jac,MAT_FINAL_ASSEMBLY,ierr)
      !CALL MatAssemblyEnd(jac,MAT_FINAL_ASSEMBLY,ierr)
      !WRITE(*,*) 'We got here 1 on proc ', PROC_ID
      !CALL MatAXPY(jac,-2.d0,Amat,UNKNOWN_NONZERO_PATTERN,ierr)
      !WRITE(*,*) 'We got here 2 on proc ', PROC_ID
      !CALL MatDuplicate(Amat,MAT_COPY_VALUES,jac,ierr)
      !CALL MatScale(jac,mult,ierr)
      CALL MatAssemblyBegin(jac,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FLUSH_ASSEMBLY,ierr)

      CALL VecScatterCreateToAll(x,ctx,x_seq,ierr)
      CALL VecScatterBegin(ctx,x,x_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,x,x_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterDestroy(ctx, ierr)

      ! CALL VecGetArrayRead(X_SEQ,PHI_FIELD,ierr)
      CALL VecGetArrayRead(x_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHIBAR_FIELD)) DEALLOCATE(PHIBAR_FIELD)
      ALLOCATE(PHIBAR_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(x_seq,PHI_FIELD_TEMP,ierr)
      CALL VecDestroy(x_seq,ierr)

      CALL COMPUTE_E_FIELD

      !CALL MatView(jac,PETSC_VIEWER_STDOUT_WORLD,ierr)
      !  Advect the particles using the guessed new potential
      IF (ALLOCATED(particles)) ALLOCATE(part_adv, SOURCE = particles)
      CALL TIMER_START(3)
      CALL ADVECT_CN_B(part_adv, .FALSE., .TRUE., jac)
      CALL TIMER_STOP(3)
      IF (JACOBIAN_TYPE == 4) CALL COMPUTE_MASS_MATRICES(part_adv)
      IF (JACOBIAN_TYPE == 6) CALL COMPUTE_DENSITY_TEMPERATURE(part_adv)
      IF (JACOBIAN_TYPE == 7) CALL COMPUTE_DENSITY_TEMPERATURE(part_adv)
      IF (ALLOCATED(part_adv)) DEALLOCATE(part_adv)


      CALL MatGetOwnershipRange( jac, Istart, Iend, ierr)
      IF (JACOBIAN_TYPE == 6) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     VALUETOADD = -QE*QE*5.d11/(EPS0*KB*11600.d0)*AREA/3.
                     CALL MatSetValue(jac,VP-1,VP-1,VALUETOADD,ADD_VALUES,ierr)
                  END IF
               END IF
            END DO
         END DO
      END IF

      IF (JACOBIAN_TYPE == 7) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     VALUETOADD = -QE*QE*CELL_NE(I)/(EPS0*KB*CELL_TE(I))*AREA/3.
                     CALL MatSetValue(jac,VP-1,VP-1,VALUETOADD,ADD_VALUES,ierr)
                  END IF
               END IF
            END DO
         END DO
      END IF
      !CALL MatAssemblyBegin(jac,MAT_FLUSH_ASSEMBLY,ierr)
      !CALL MatAssemblyEnd(jac,MAT_FLUSH_ASSEMBLY,ierr)

      !DO I = 0, U2D_GRID%NUM_NODES - 1
      !   IF (IS_DIRICHLET(I)) THEN
      !      CALL MatSetValue(jac,I,I,-2.d0,INSERT_VALUES,ierr)
      !   END IF
      !END DO

      
      CALL MatAssemblyBegin(jac,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FLUSH_ASSEMBLY,ierr)

      !CALL MatSetValue(jac,0,9,1.234d0,ADD_VALUES,ierr)

      !CALL MatAssemblyBegin(jac,MAT_FINAL_ASSEMBLY,ierr)
      !CALL MatAssemblyEnd(jac,MAT_FINAL_ASSEMBLY,ierr)









      CALL MatGetOwnershipRange( jac, Istart, Iend, ierr)




      IF (JACOBIAN_TYPE == 5) THEN

         CALL MatCreate(PETSC_COMM_WORLD,Qmat,ierr)
         CALL MatSetSizes(Qmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
         CALL MatSetType(Qmat, MATMPIAIJ, ierr)
         CALL MatMPIAIJSetPreallocation(Qmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
         CALL MatSetFromOptions(Qmat,ierr)
         CALL MatSetUp(Qmat,ierr)

         CALL MatCreate(PETSC_COMM_WORLD,Rmat,ierr)
         CALL MatSetSizes(Rmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
         CALL MatSetType(Rmat, MATMPIAIJ, ierr)
         CALL MatMPIAIJSetPreallocation(Rmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
         CALL MatSetFromOptions(Rmat,ierr)
         CALL MatSetUp(Rmat,ierr)

         IF (DIMS == 2) THEN
            DO I = 1, NCELLS
               AREA = U2D_GRID%CELL_AREAS(I)
               FACTOR1 = 0.25*DT*DT*KB*CELL_TE(I)/ME
               FACTOR2 = 0.25*DT*DT*QE*QE*CELL_NE(I)/EPS0/ME
               ! We need to ADD to a sparse matrix entry.
               DO P = 1, 3
                  VP = U2D_GRID%CELL_NODES(P,I)
                  IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,I)
                        IF (Q==P) THEN
                           MPQ = AREA/6.
                        ELSE
                           MPQ = AREA/12.
                        END IF
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I) &
                                  + U2D_GRID%BASIS_COEFFS(2,P,I)*U2D_GRID%BASIS_COEFFS(2,Q,I))
                        
                        CALL MatSetValue(Qmat,VP-1,VQ-1,MPQ,ADD_VALUES,ierr)
                        CALL MatSetValue(Qmat,VP-1,VQ-1,KPQ*FACTOR1,ADD_VALUES,ierr)
                        CALL MatSetValue(Rmat,VP-1,VQ-1,KPQ*FACTOR2,ADD_VALUES,ierr)
                     END DO
                  END IF
               END DO
   
            END DO
         ELSE
            CALL ERROR_ABORT('Not implemented!')
         END IF

         CALL MatAssemblyBegin(Qmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(Qmat,MAT_FINAL_ASSEMBLY,ierr)

         CALL MatAssemblyBegin(Rmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(Rmat,MAT_FINAL_ASSEMBLY,ierr)

         ! CALL PetscViewerBinaryOpen(PETSC_COMM_WORLD, 'QMatrix', FILE_MODE_WRITE, viewer, ierr)
         ! CALL MatView(Qmat,viewer,ierr)
         ! CALL PetscViewerDestroy(viewer,ierr)
         ! WRITE(*,*) 'Q written to file.'

         ! CALL PetscViewerBinaryOpen(PETSC_COMM_WORLD, 'RMatrix', FILE_MODE_WRITE, viewer, ierr)
         ! CALL MatView(Rmat,viewer,ierr)
         ! CALL PetscViewerDestroy(viewer,ierr)
         ! WRITE(*,*) 'R written to file.'

         ! CALL SLEEP(10)

      END IF


      ! Accumulate Jacobian. All this is in principle not needed since we already have Amat.
      IF (DIMS == 1) THEN
         DO I = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 2
               VP = U1D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 2
                        VQ = U1D_GRID%CELL_NODES(Q,I)
                        KPQ = LENGTH*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I))

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(jac,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      ELSE IF (DIMS == 2) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,I)
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I) &
                                  + U2D_GRID%BASIS_COEFFS(2,P,I)*U2D_GRID%BASIS_COEFFS(2,Q,I))
                        
                        IF (AXI) THEN
                           V1 = U2D_GRID%CELL_NODES(1,I)
                           V2 = U2D_GRID%CELL_NODES(2,I)
                           V3 = U2D_GRID%CELL_NODES(3,I)  
                           KPQ = KPQ*(U2D_GRID%NODE_COORDS(2, V1) &
                                    + U2D_GRID%NODE_COORDS(2, V2) &
                                    + U2D_GRID%NODE_COORDS(2, V3))/3.
                        END IF

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(jac,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      ELSE IF (DIMS == 3) THEN
         DO I = 1, NCELLS
            VOLUME = U3D_GRID%CELL_VOLUMES(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 4
                        VQ = U3D_GRID%CELL_NODES(Q,I)
                        KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                                    + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                                    + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I))

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(jac,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      END IF

      CALL MatAssemblyBegin(jac,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FLUSH_ASSEMBLY,ierr)

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) CALL MatSetValue(jac,I,I,-2.d0,INSERT_VALUES,ierr)
      END DO





      !CALL MatAXPY(jac,mult,Amat,DIFFERENT_NONZERO_PATTERN,ierr)
      !IF (PROC_ID == 0) WRITE(*,*) 'jac matrix'
      !CALL MatView(jac,PETSC_VIEWER_STDOUT_WORLD,ierr)
      !IF (PROC_ID == 0) WRITE(*,*) 'Amat matrix'
      !CALL MatView(Amat,PETSC_VIEWER_STDOUT_WORLD,ierr)
      CALL MatAssemblyBegin(jac,MAT_FINAL_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FINAL_ASSEMBLY,ierr)

      flg  = PETSC_FALSE
      CALL PetscOptionsHasName(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER,"-snes_mf_operator",flg,ierr)
      IF (flg) THEN  ! We want only the preconditioner to be filled. The Jacobian is computed from finite differencing.
         CALL MatSetFromOptions(prec,ierr)
         CALL MatSetUp(prec,ierr)
         CALL MatAssemblyBegin(prec,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(prec,MAT_FINAL_ASSEMBLY,ierr)
      END IF



      !jac = prec
 
      ! CALL PetscViewerBinaryOpen(PETSC_COMM_WORLD, 'JacobianMatrix', FILE_MODE_WRITE, viewer, ierr)
      ! CALL PetscViewerDrawOpen(PETSC_COMM_WORLD,PETSC_NULL_CHARACTER, &
      !                          PETSC_NULL_CHARACTER,0,0,684,684,viewer,ierr)
      ! CALL MatView(prec,viewer,ierr)
      ! CALL PetscSleep(5.d0,ierr)
      ! CALL PetscViewerDestroy(viewer,ierr)

      ! CALL PetscViewerDrawOpen(PETSC_COMM_WORLD,PETSC_NULL_CHARACTER, &
      ! PETSC_NULL_CHARACTER,0,0,684,684,viewer,ierr)
      ! CALL MatView(jac,viewer,ierr)
      ! CALL PetscSleep(5.d0,ierr)
      ! CALL PetscViewerDestroy(viewer,ierr)
      ! WRITE(*,*) 'Jacobian written to file.'
      ! CALL SLEEP(10)


   END SUBROUTINE FormJacobian




   SUBROUTINE FormFunctionAndJacobian(snes,x,f,dummy,ierr_l)

      ! SNES variable x is the mid-step potential \phi^{n+1/2}.

      IMPLICIT NONE

      SNES snes
      Vec x,f


      PetscErrorCode ierr_l
      INTEGER dummy(*)
      PetscScalar, POINTER :: RESIDUAL(:)
      CHARACTER(LEN=512)  :: filename

      REAL(KIND=8) :: X1, X2, X3, Y1, Y2, Y3, K11, K22, K33, K12, K23, K13, AREA
      INTEGER :: V1, V2, V3, I
      INTEGER :: P, Q, VP, VQ
      REAL(KIND=8) :: KPQ, VOLUME, LENGTH
      REAL(KIND=8) :: MPQ, FACTOR1, FACTOR2
      INTEGER :: ELECTRON_S_ID

      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE :: part_adv

      !CALL VecView(x,PETSC_VIEWER_STDOUT_WORLD,ierr)

      IF (PROC_ID == 0) THEN
         WRITE(*,*) 'FormFunctionAndJacobian Called'
      END IF



      CALL MatMPIAIJSetPreallocation(Jmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
      CALL MatSetFromOptions(Jmat,ierr)
      CALL MatSetUp(Jmat,ierr)
      CALL MatZeroEntries(Jmat,ierr)
      CALL MatAssemblyBegin(Jmat,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Jmat,MAT_FLUSH_ASSEMBLY,ierr)



      CALL VecScatterCreateToAll(x,ctx,x_seq,ierr)
      CALL VecScatterBegin(ctx,x,x_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,x,x_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterDestroy(ctx, ierr)

      ! CALL VecGetArrayRead(X_SEQ,PHI_FIELD,ierr)
      CALL VecGetArrayRead(x_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHIBAR_FIELD)) DEALLOCATE(PHIBAR_FIELD)
      ALLOCATE(PHIBAR_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(x_seq,PHI_FIELD_TEMP,ierr)
      CALL VecDestroy(x_seq,ierr)

      ! Compute the RHS corresponding to PHIBAR_FIELD
      PHI_FIELD_NEW = 2.*PHIBAR_FIELD - PHI_FIELD

      ALLOCATE(RHS_NEW, SOURCE = RHS)
      RHS_NEW = 0.d0

      IF (DIMS == 1) THEN
         DO I = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
            V1 = U1D_GRID%CELL_NODES(1,I)
            V2 = U1D_GRID%CELL_NODES(2,I)


            K11 = 1.0/LENGTH
            K22 = 1.0/LENGTH
            K12 =-1.0/LENGTH

            RHS_NEW(V1-1) = RHS_NEW(V1-1) + K11*PHI_FIELD_NEW(V1) + K12*PHI_FIELD_NEW(V2)
            RHS_NEW(V2-1) = RHS_NEW(V2-1) + K12*PHI_FIELD_NEW(V1) + K22*PHI_FIELD_NEW(V2)
         END DO
      ELSE IF (DIMS == 2) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            V1 = U2D_GRID%CELL_NODES(1,I)
            V2 = U2D_GRID%CELL_NODES(2,I)
            V3 = U2D_GRID%CELL_NODES(3,I)            
            X1 = U2D_GRID%NODE_COORDS(1, V1)
            X2 = U2D_GRID%NODE_COORDS(1, V2)
            X3 = U2D_GRID%NODE_COORDS(1, V3)
            Y1 = U2D_GRID%NODE_COORDS(2, V1)
            Y2 = U2D_GRID%NODE_COORDS(2, V2)
            Y3 = U2D_GRID%NODE_COORDS(2, V3)
            K11 = 0.25*((Y2-Y3)**2 + (X2-X3)**2)/AREA
            K22 = 0.25*((Y1-Y3)**2 + (X1-X3)**2)/AREA
            K33 = 0.25*((Y2-Y1)**2 + (X2-X1)**2)/AREA
            K12 =-0.25*((Y2-Y3)*(Y1-Y3) + (X2-X3)*(X1-X3))/AREA
            K23 = 0.25*((Y1-Y3)*(Y2-Y1) + (X1-X3)*(X2-X1))/AREA
            K13 =-0.25*((Y2-Y3)*(Y2-Y1) + (X2-X3)*(X2-X1))/AREA
            IF (AXI) THEN
               K11 = K11*(Y1+Y2+Y3)/3.
               K22 = K22*(Y1+Y2+Y3)/3.
               K33 = K33*(Y1+Y2+Y3)/3.
               K12 = K12*(Y1+Y2+Y3)/3.
               K23 = K23*(Y1+Y2+Y3)/3.
               K13 = K13*(Y1+Y2+Y3)/3.
            END IF

            RHS_NEW(V1-1) = RHS_NEW(V1-1) + K11*PHI_FIELD_NEW(V1) + K12*PHI_FIELD_NEW(V2) + K13*PHI_FIELD_NEW(V3)
            RHS_NEW(V2-1) = RHS_NEW(V2-1) + K12*PHI_FIELD_NEW(V1) + K22*PHI_FIELD_NEW(V2) + K23*PHI_FIELD_NEW(V3)
            RHS_NEW(V3-1) = RHS_NEW(V3-1) + K13*PHI_FIELD_NEW(V1) + K23*PHI_FIELD_NEW(V2) + K33*PHI_FIELD_NEW(V3)
         END DO
      ELSE IF (DIMS == 3) THEN
         DO I = 1, NCELLS
            VOLUME = U3D_GRID%CELL_VOLUMES(I)
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,I)
               DO Q = 1, 4
                  VQ = U3D_GRID%CELL_NODES(Q,I)
                  KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                              + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                              + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I))
                  RHS_NEW(VQ-1) = RHS_NEW(VQ-1) + KPQ*PHI_FIELD_NEW(VP)
               END DO
            END DO
         END DO 
      END IF

      DO I = 0, NNODES-1
         IF (IS_DIRICHLET(I)) THEN
            !RHS_NEW(I) = DIRICHLET(I)
            RHS_NEW(I) = PHI_FIELD_NEW(I+1)
         ELSE IF (IS_NEUMANN(I)) THEN
            RHS_NEW(I) = RHS_NEW(I) + NEUMANN(I)
         END IF
      END DO



      CALL COMPUTE_E_FIELD

      !  Advect the particles using the guessed new potential
      IF (ALLOCATED(particles)) ALLOCATE(part_adv, SOURCE = particles)
      CALL TIMER_START(3)
      CALL ADVECT_CN_B(part_adv, .FALSE., .TRUE., Jmat)
      CALL TIMER_STOP(3)
      CALL DEPOSIT_CHARGE(part_adv)
      IF (JACOBIAN_TYPE == 4) CALL COMPUTE_MASS_MATRICES(part_adv)
      IF (ALLOCATED(part_adv)) DEALLOCATE(part_adv)

      ! Compute the new potential from the charge distribution
      !CALL SOLVE_POISSON

      ! Compute the residual
      CALL VecGetOwnershipRange(f,Istart,Iend,ierr)

      CALL VecGetArray(f,RESIDUAL,ierr_l)
      RESIDUAL = RHS(Istart:Iend-1) - RHS_NEW(Istart:Iend-1)
      !RESIDUAL = PHI_FIELD(Istart+1:Iend) + PHI_FIELD_OLD(Istart+1:Iend) - 2.*PHIBAR_FIELD(Istart+1:Iend)
      CALL VecRestoreArray(f,RESIDUAL,ierr_l)


      CALL VecNorm(f,NORM_2,norm,ierr)
      IF (PROC_ID == 0) THEN
         !WRITE(*,*) ' PHI_FIELD = ', PHI_FIELD
         WRITE(*,*) '||RESIDUAL|| = ', norm !, ' with potential ', PHIBAR_FIELD
   
         WRITE(filename, "(A,A)") TRIM(ADJUSTL(RESIDUAL_SAVE_PATH)), "residuals" ! Compose filename   
         OPEN(66331, FILE=filename, POSITION='append', STATUS='unknown', ACTION='write')
         WRITE(66331,*) tID, norm
         CLOSE(66331)
      END IF

      DEALLOCATE(RHS_NEW)






      
      CALL MatAssemblyBegin(Jmat,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Jmat,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatGetOwnershipRange( Jmat, Istart, Iend, ierr)



      IF (JACOBIAN_TYPE == 5) THEN

         CALL MatCreate(PETSC_COMM_WORLD,Qmat,ierr)
         CALL MatSetSizes(Qmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
         CALL MatSetType(Qmat, MATMPIAIJ, ierr)
         CALL MatMPIAIJSetPreallocation(Qmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
         CALL MatSetFromOptions(Qmat,ierr)
         CALL MatSetUp(Qmat,ierr)

         CALL MatCreate(PETSC_COMM_WORLD,Rmat,ierr)
         CALL MatSetSizes(Rmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
         CALL MatSetType(Rmat, MATMPIAIJ, ierr)
         CALL MatMPIAIJSetPreallocation(Rmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY,ierr) ! DBDBDBDBDBDB Large preallocation!
         CALL MatSetFromOptions(Rmat,ierr)
         CALL MatSetUp(Rmat,ierr)


         IF (DIMS == 2) THEN
            DO I = 1, NCELLS
               AREA = U2D_GRID%CELL_AREAS(I)
               FACTOR1 = 0.25*DT*DT*KB*CELL_TE(I)/ME
               FACTOR2 = -0.25*DT*DT*QE*QE*CELL_NE(I)/EPS0/ME
               ! We need to ADD to a sparse matrix entry.
               DO P = 1, 3
                  VP = U2D_GRID%CELL_NODES(P,I)
                  IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,I)
                        IF (Q==P) THEN
                           MPQ = AREA/6.
                        ELSE
                           MPQ = AREA/12.
                        END IF
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I) &
                                  + U2D_GRID%BASIS_COEFFS(2,P,I)*U2D_GRID%BASIS_COEFFS(2,Q,I))
                        
                        CALL MatSetValue(Qmat,VP-1,VQ-1,MPQ,ADD_VALUES,ierr)
                        CALL MatSetValue(Qmat,VP-1,VQ-1,KPQ*FACTOR1,ADD_VALUES,ierr)
                        CALL MatSetValue(Rmat,VP-1,VQ-1,KPQ*FACTOR2,ADD_VALUES,ierr)
                     END DO
                  END IF
               END DO
   
            END DO
         ELSE
            CALL ERROR_ABORT('Not implemented!')
         END IF

         CALL MatAssemblyBegin(Qmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(Qmat,MAT_FINAL_ASSEMBLY,ierr)

         CALL MatAssemblyBegin(Rmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(Rmat,MAT_FINAL_ASSEMBLY,ierr)

         CALL MatGetOrdering(Qmat, MATORDERINGNATURAL, rowperm, colperm, ierr)

         WRITE(*,*) 'Solved MatGetOrdering'

         CALL MatGetFactor(Qmat, MATSOLVERMUMPS, MAT_FACTOR_LU, Qmatfact,ierr)
         WRITE(*,*) 'Solved MatGetFactor'

         CALL MatLUFactorSymbolic(Qmatfact, Qmat, rowperm, colperm, info, ierr)
         WRITE(*,*) 'Solved MatLUFactorSymbolic'
         CALL MatLUFactorNumeric(Qmatfact, Qmat, info,ierr)
         WRITE(*,*) 'Solved MatLUFactorNumeric'
         CALL MatMatSolve(Qmatfact, Rmat, Jmat, ierr)

      END IF


      ! Accumulate Jacobian. All this is in principle not needed since we already have Amat.

      IF (DIMS == 1) THEN
         DO I = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 2
               VP = U1D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 2
                        VQ = U1D_GRID%CELL_NODES(Q,I)
                        KPQ = LENGTH*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I))

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(Jmat,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      ELSE IF (DIMS == 2) THEN
         DO I = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,I)
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,I)*U2D_GRID%BASIS_COEFFS(1,Q,I) &
                                  + U2D_GRID%BASIS_COEFFS(2,P,I)*U2D_GRID%BASIS_COEFFS(2,Q,I))
                        
                        IF (AXI) THEN
                           V1 = U2D_GRID%CELL_NODES(1,I)
                           V2 = U2D_GRID%CELL_NODES(2,I)
                           V3 = U2D_GRID%CELL_NODES(3,I)  
                           KPQ = KPQ*(U2D_GRID%NODE_COORDS(2, V1) &
                                    + U2D_GRID%NODE_COORDS(2, V2) &
                                    + U2D_GRID%NODE_COORDS(2, V3))/3.
                        END IF

                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(Jmat,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      ELSE IF (DIMS == 3) THEN
         DO I = 1, NCELLS
            VOLUME = U3D_GRID%CELL_VOLUMES(I)
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,I)
               IF (VP-1 >= Istart .AND. VP-1 < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP-1)) THEN
                     DO Q = 1, 4
                        VQ = U3D_GRID%CELL_NODES(Q,I)
                        KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,I)*U3D_GRID%BASIS_COEFFS(1,Q,I) &
                                    + U3D_GRID%BASIS_COEFFS(2,P,I)*U3D_GRID%BASIS_COEFFS(2,Q,I) &
                                    + U3D_GRID%BASIS_COEFFS(3,P,I)*U3D_GRID%BASIS_COEFFS(3,Q,I))
                        
                        IF (JACOBIAN_TYPE == 3 .OR. JACOBIAN_TYPE == 4) THEN
                           KPQ = KPQ * (MASS_MATRIX(I)+1)
                        END IF

                        CALL MatSetValue(Jmat,VP-1,VQ-1,-2.*KPQ,ADD_VALUES,ierr)
                     END DO
                  END IF
               END IF
            END DO

         END DO
      END IF

      CALL MatAssemblyBegin(Jmat,MAT_FLUSH_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Jmat,MAT_FLUSH_ASSEMBLY,ierr)

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) CALL MatSetValue(Jmat,I,I,-2.d0,INSERT_VALUES,ierr)
      END DO

      CALL MatAssemblyBegin(Jmat,MAT_FINAL_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(Jmat,MAT_FINAL_ASSEMBLY,ierr)

      ! CALL MatView(Jmat,PETSC_VIEWER_DRAW_WORLD,ierr)

   END SUBROUTINE FormFunctionAndJacobian




   SUBROUTINE COMPUTE_MASS_MATRICES(part_to_deposit)

      IMPLICIT NONE

      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: part_to_deposit
      INTEGER :: JP, IC

      REAL(KIND=8) :: CHARGE, SPWT
      INTEGER :: SIZEC



      IF (GRID_TYPE == UNSTRUCTURED) THEN
         SIZEC = NCELLS
      ELSE
         CALL ERROR_ABORT('Not implemented.')
      END IF

      IF (.NOT. ALLOCATED(MASS_MATRIX)) ALLOCATE(MASS_MATRIX(SIZEC))
      MASS_MATRIX = 0.d0

      DO JP = 1, NP_PROC
         CHARGE = SPECIES(part_to_deposit(JP)%S_ID)%CHARGE
         SPWT = SPECIES(part_to_deposit(JP)%S_ID)%SPWT
         IF (ABS(CHARGE) .LT. 1.d-6) CYCLE

         IF (GRID_TYPE == UNSTRUCTURED) THEN
            IC = part_to_deposit(JP)%IC

            IF (DIMS == 1) THEN
               
               MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*part_to_deposit(JP)%DTRIM/EPS0/U1D_GRID%SEGMENT_LENGTHS(IC)/(YMAX-YMIN) &
                                 /(ZMAX-ZMIN)*FNUM*SPWT * (QE*CHARGE)**2/SPECIES(part_to_deposit(JP)%S_ID)%MOLECULAR_MASS

            ELSE IF (DIMS == 2) THEN
               
               MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*part_to_deposit(JP)%DTRIM/EPS0/U2D_GRID%CELL_AREAS(IC)/(ZMAX-ZMIN)*FNUM &
                                 *SPWT * (QE*CHARGE)**2/SPECIES(part_to_deposit(JP)%S_ID)%MOLECULAR_MASS

            ELSE IF (DIMS == 3) THEN

               MASS_MATRIX(IC) = MASS_MATRIX(IC) + 0.25*DT*part_to_deposit(JP)%DTRIM/EPS0/U3D_GRID%CELL_VOLUMES(IC)*FNUM*SPWT &
                                 * (QE*CHARGE)**2/SPECIES(part_to_deposit(JP)%S_ID)%MOLECULAR_MASS

            END IF
         ELSE

            CALL ERROR_ABORT('Not implemented.')

         END IF
      END DO

      IF (PROC_ID .EQ. 0) THEN
         CALL MPI_REDUCE(MPI_IN_PLACE, MASS_MATRIX, SIZEC, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      ELSE
         CALL MPI_REDUCE(MASS_MATRIX,  MASS_MATRIX, SIZEC, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      END IF

      CALL MPI_BCAST(MASS_MATRIX, SIZEC, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

   END SUBROUTINE COMPUTE_MASS_MATRICES




   SUBROUTINE COMPUTE_DENSITY_TEMPERATURE(part_to_deposit)

      IMPLICIT NONE

      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: part_to_deposit

      INTEGER, DIMENSION(:), ALLOCATABLE      :: TIMESTEP_NP
   
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_VX
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_VY
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_VZ

      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_VX2
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_VY2
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_VZ2

      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_TTRX
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_TTRY
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: TIMESTEP_TTRZ
      
      INTEGER :: JP, IC, ELECTRON_S_ID
      REAL(KIND=8) :: NUMPART, SPWT

      ELECTRON_S_ID = SPECIES_NAME_TO_ID('e')
      SPWT = SPECIES(ELECTRON_S_ID)%SPWT

      IF (.NOT. GRID_TYPE == UNSTRUCTURED) CALL ERROR_ABORT('Not implemented.')


      IF (.NOT. ALLOCATED(CELL_NE)) ALLOCATE(CELL_NE(NCELLS))
      CELL_NE = 0
      IF (.NOT. ALLOCATED(CELL_TE)) ALLOCATE(CELL_TE(NCELLS))
      CELL_TE = 0

      ALLOCATE(TIMESTEP_NP(NCELLS))

      ALLOCATE(TIMESTEP_VX(NCELLS))
      ALLOCATE(TIMESTEP_VY(NCELLS))
      ALLOCATE(TIMESTEP_VZ(NCELLS))

      ALLOCATE(TIMESTEP_VX2(NCELLS))
      ALLOCATE(TIMESTEP_VY2(NCELLS))
      ALLOCATE(TIMESTEP_VZ2(NCELLS))

      ALLOCATE(TIMESTEP_TTRX(NCELLS))
      ALLOCATE(TIMESTEP_TTRY(NCELLS))
      ALLOCATE(TIMESTEP_TTRZ(NCELLS))

      TIMESTEP_NP = 0

      TIMESTEP_VX = 0
      TIMESTEP_VY = 0
      TIMESTEP_VZ = 0

      TIMESTEP_VX2 = 0
      TIMESTEP_VY2 = 0
      TIMESTEP_VZ2 = 0

      TIMESTEP_TTRX = 0
      TIMESTEP_TTRY = 0
      TIMESTEP_TTRZ = 0

      DO JP = 1, NP_PROC
         IF (part_to_deposit(JP)%S_ID .NE. ELECTRON_S_ID) CYCLE

         IC = part_to_deposit(JP)%IC

         TIMESTEP_NP(IC) = TIMESTEP_NP(IC) + 1
         TIMESTEP_VX(IC) = TIMESTEP_VX(IC) + part_to_deposit(JP)%VX
         TIMESTEP_VY(IC) = TIMESTEP_VY(IC) + part_to_deposit(JP)%VY
         TIMESTEP_VZ(IC) = TIMESTEP_VZ(IC) + part_to_deposit(JP)%VZ
         TIMESTEP_VX2(IC) = TIMESTEP_VX2(IC) + part_to_deposit(JP)%VX*part_to_deposit(JP)%VX
         TIMESTEP_VY2(IC) = TIMESTEP_VY2(IC) + part_to_deposit(JP)%VY*part_to_deposit(JP)%VY
         TIMESTEP_VZ2(IC) = TIMESTEP_VZ2(IC) + part_to_deposit(JP)%VZ*part_to_deposit(JP)%VZ

      END DO

      ! Collect data from all the processes
      IF (PROC_ID .EQ. 0) THEN
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_NP,  NCELLS, MPI_INTEGER,          MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_VX,  NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_VY,  NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_VZ,  NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_VX2, NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_VY2, NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(MPI_IN_PLACE,  TIMESTEP_VZ2, NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)

         DO IC = 1, NCELLS
            IF (TIMESTEP_NP(IC) .GT. 1) THEN
               NUMPART = DBLE(TIMESTEP_NP(IC))
               
               TIMESTEP_VX(IC) = TIMESTEP_VX(IC) / NUMPART
               TIMESTEP_VY(IC) = TIMESTEP_VY(IC) / NUMPART
               TIMESTEP_VZ(IC) = TIMESTEP_VZ(IC) / NUMPART
               TIMESTEP_TTRX(IC) = ME / KB &
                  * (TIMESTEP_VX2(IC)/NUMPART - TIMESTEP_VX(IC)*TIMESTEP_VX(IC))
               TIMESTEP_TTRY(IC) = ME / KB &
                  * (TIMESTEP_VY2(IC)/NUMPART - TIMESTEP_VY(IC)*TIMESTEP_VY(IC))
               TIMESTEP_TTRZ(IC) = ME / KB &
                  * (TIMESTEP_VZ2(IC)/NUMPART - TIMESTEP_VZ(IC)*TIMESTEP_VZ(IC))
            END IF
         END DO
   
         IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 1) THEN
            CELL_NE = TIMESTEP_NP*FNUM*SPWT / U1D_GRID%CELL_VOLUMES
         ELSE IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 2) THEN
            CELL_NE = TIMESTEP_NP*FNUM*SPWT / U2D_GRID%CELL_VOLUMES
         ELSE IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 3) THEN
            CELL_NE = TIMESTEP_NP*FNUM*SPWT / U3D_GRID%CELL_VOLUMES
         END IF
         CELL_TE = (TIMESTEP_TTRX + TIMESTEP_TTRY + TIMESTEP_TTRZ) / 3.

      ELSE
         CALL MPI_REDUCE(TIMESTEP_NP,   TIMESTEP_NP,  NCELLS, MPI_INTEGER,          MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(TIMESTEP_VX,   TIMESTEP_VX,  NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(TIMESTEP_VY,   TIMESTEP_VY,  NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(TIMESTEP_VZ,   TIMESTEP_VZ,  NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(TIMESTEP_VX2,  TIMESTEP_VX2, NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(TIMESTEP_VY2,  TIMESTEP_VY2, NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
         CALL MPI_REDUCE(TIMESTEP_VZ2,  TIMESTEP_VZ2, NCELLS, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      END IF

      CALL MPI_BCAST(CELL_NE, NCELLS, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
      CALL MPI_BCAST(CELL_TE, NCELLS, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

      DEALLOCATE(TIMESTEP_NP)

      DEALLOCATE(TIMESTEP_VX)
      DEALLOCATE(TIMESTEP_VY)
      DEALLOCATE(TIMESTEP_VZ)

      DEALLOCATE(TIMESTEP_VX2)
      DEALLOCATE(TIMESTEP_VY2)
      DEALLOCATE(TIMESTEP_VZ2)

      DEALLOCATE(TIMESTEP_TTRX)
      DEALLOCATE(TIMESTEP_TTRY)
      DEALLOCATE(TIMESTEP_TTRZ)

   END SUBROUTINE COMPUTE_DENSITY_TEMPERATURE

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE ADVECT_CN -> Advects particles in the domain using a Crank-Nicholson scheme for fully implicit !!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE ADVECT_CN(part_adv, FINAL, COMPUTE_JACOBIAN, jac)

      ! This subroutine advects the particles belonging to the processor.
      ! Particles are advected for a timestep DT. A temporary variable DTRIM is
      ! used: if a collision with a wall happens, the wall_collision subroutine 
      ! is called, the free flight time before collision is computed, and then 
      ! advection is performed for the remaining time. ! TO BE IMPLEMENTED!
      !
      ! After the advection, periodic BCs are applied, so that the periodic 
      ! coordinates stay into the domain boundaries.
      !
      ! Finally, if particles are out of the domain (and it happens only if 
      ! the periodicity wasn't active for some direction), remove them. 

      IMPLICIT NONE

      Mat jac
      Mat dxde, dxdexmat, dxdeymat, dydexmat, dydeymat
      !PetscInt row
      PetscInt ncols
      PetscInt, POINTER :: cols(:)
      PetscScalar, POINTER :: dxdexvals(:), dxdeyvals(:), dydexvals(:), dydeyvals(:), vals(:)
      PetscInt first_row, last_row

      !PetscViewer  viewer

      LOGICAL, INTENT(IN) :: FINAL, COMPUTE_JACOBIAN
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: part_adv

      INTEGER      :: IP, IC, I, J, OLD_IC, JJ, SIZE
      INTEGER      :: BOUNDCOLL, FACE_PG, NEIGHBOR
      REAL(KIND=8) :: DTCOLL, TOTDTCOLL, rfp, QOM
      REAL(KIND=8) :: COEFA, COEFB, COEFC, DELTA, ALPHA, BETA, GAMMA, DTADV
      !REAL(KIND=8), DIMENSION(2) :: TEST
      REAL(KIND=8), DIMENSION(4) :: NORMX, NORMY, XW, YW, ZW, BOUNDPOS
      ! REAL(KIND=8) :: XCOLL, YCOLL, ZCOLL
      LOGICAL, DIMENSION(:), ALLOCATABLE :: REMOVE_PART
      REAL(KIND=8), DIMENSION(3) :: E, B
      REAL(KIND=8) ::V_PERP, VDUMMY, EROT, EVIB, VDOTN, WALL_TEMP
      INTEGER :: S_ID
      LOGICAL :: HASCOLLIDED
      REAL(KIND=8) :: EDGE_X1, EDGE_Y1, EDGE_X2, EDGE_Y2
      INTEGER, DIMENSION(:), ALLOCATABLE :: LOCAL_BOUNDARY_COLL_COUNT, LOCAL_WALL_COLL_COUNT
      REAL(KIND=8) :: WEIGHT_RATIO
      TYPE(PARTICLE_DATA_STRUCTURE) :: NEWparticle
      INTEGER, DIMENSION(3) :: NEXTVERT
      INTEGER, DIMENSION(8) :: EDGEINDEX
      REAL(KIND=8), DIMENSION(8) :: COLLTIMES
      INTEGER, DIMENSION(2000) :: EBARIDX
      REAL(KIND=8), DIMENSION(2000) :: DVXDEX, DVYDEX, DVXDEY, DVYDEY, DXDEX, DYDEX, DXDEY, DYDEY, DTDEX, DTDEY, &
      DTDEXPREC, DTDEYPREC, DALPHADEX, DALPHADEY, DBETADEX, DBETADEY, DGAMMADEX, DGAMMADEY
      REAL(KIND=8) :: NEWVX, NEWVY
      INTEGER :: LOC, NUMSTEPS, MAXNUMSTEPS
      REAL(KIND=8) :: VALXX, VALXY, VALYX, VALYY
      REAL(KIND=8) :: DPSI1DX, DPSI1DY, DPSI2DX, DPSI2DY, DPSI3DX, DPSI3DY, DPSJ1DX, DPSJ1DY, DPSJ2DX, DPSJ2DY, DPSJ3DX, DPSJ3DY
      INTEGER :: V1I, V2I, V3I, V1J, V2J, V3J
      REAL(KIND=8) :: X_TEMP, Y_TEMP, Z_TEMP, VX_TEMP, VY_TEMP, VZ_TEMP
      REAL(KIND=8), DIMENSION(3) :: FACE_NORMAL, FACE_TANG1, FACE_TANG2
      REAL(KIND=8) :: V_TANG1, V_TANG2
      REAL(KIND=8), DIMENSION(3) :: TANG1, TANG2
      REAL(KIND=8) :: VDOTTANG1, VRM, RN, R1, R2, THETA1, THETA2, DOT_NORM, VTANGENT
      INTEGER :: NI, NJ, VNI, VNJ

      INTEGER :: NCROSSINGS

      INTEGER :: NCOLSXX, NCOLSXY, NCOLSYX, NCOLSYY
      INTEGER, DIMENSION(:), ALLOCATABLE :: COLSXX, COLSXY, COLSYX, COLSYY
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: DXDEXV, DXDEYV, DYDEXV, DYDEYV

      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: DXDEBAR, DVDEBAR

      LOGICAL :: FLUIDBOUNDARY
      INTEGER :: NEIGHBORPG
      REAL(KIND=8) :: CHARGE, K, PSIP, RHO_Q, SPWT
      INTEGER :: VP

      !REAL(KIND=8) :: CHECKVALUE

      ! IF (tID == 4 .AND. FINAL) THEN
      !    OPEN(66332, FILE='crossings', POSITION='append', STATUS='unknown', ACTION='write')
      ! END IF

      IF (JACOBIAN_TYPE .LT. 0 .OR. JACOBIAN_TYPE .GT. 7) CALL ERROR_ABORT('Jacobian type not supported.')

      SIZE = NCELLS

      MAXNUMSTEPS = 0
      IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 1) THEN
         CALL MatCreate(PETSC_COMM_WORLD,dxde,ierr)
         CALL MatSetSizes(dxde,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
         CALL MatSetType(dxde, MATMPIAIJ, ierr)
         !CALL MatSetOption(dxde,MAT_SPD,PETSC_TRUE,ierr)
         CALL MatMPIAIJSetPreallocation(dxde,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
         CALL MatSetFromOptions(dxde, ierr)
         CALL MatSetUp(dxde,ierr)

         CALL MatCreate(PETSC_COMM_WORLD,dxdexmat,ierr)
         CALL MatSetSizes(dxdexmat,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
         CALL MatSetType(dxdexmat, MATMPIAIJ, ierr)
         !CALL MatSetOption(dxdexmat,MAT_SPD,PETSC_TRUE,ierr)
         CALL MatMPIAIJSetPreallocation(dxdexmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
         CALL MatSetFromOptions(dxdexmat, ierr)
         CALL MatSetUp(dxdexmat,ierr)

         CALL MatCreate(PETSC_COMM_WORLD,dxdeymat,ierr)
         CALL MatSetSizes(dxdeymat,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
         CALL MatSetType(dxdeymat, MATMPIAIJ, ierr)
         !CALL MatSetOption(dxdeymat,MAT_SPD,PETSC_TRUE,ierr)
         CALL MatMPIAIJSetPreallocation(dxdeymat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
         CALL MatSetFromOptions(dxdeymat, ierr)
         CALL MatSetUp(dxdeymat,ierr)

         CALL MatCreate(PETSC_COMM_WORLD,dydexmat,ierr)
         CALL MatSetSizes(dydexmat,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
         CALL MatSetType(dydexmat, MATMPIAIJ, ierr)
         !CALL MatSetOption(dydexmat,MAT_SPD,PETSC_TRUE,ierr)
         CALL MatMPIAIJSetPreallocation(dydexmat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
         CALL MatSetFromOptions(dydexmat, ierr)
         CALL MatSetUp(dydexmat,ierr)

         CALL MatCreate(PETSC_COMM_WORLD,dydeymat,ierr)
         CALL MatSetSizes(dydeymat,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
         CALL MatSetType(dydeymat, MATMPIAIJ, ierr)
         !CALL MatSetOption(dydeymat,MAT_SPD,PETSC_TRUE,ierr)
         CALL MatMPIAIJSetPreallocation(dydeymat,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
         CALL MatSetFromOptions(dydeymat, ierr)
         CALL MatSetUp(dydeymat,ierr)

      ELSE IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 2) THEN
         
         CALL MatCreate(PETSC_COMM_WORLD,dxde,ierr)
         CALL MatSetSizes(dxde,PETSC_DECIDE, PETSC_DECIDE, SIZE, SIZE, ierr)
         CALL MatSetType(dxde, MATMPIAIJ, ierr)
         !CALL MatSetOption(dxde,MAT_SPD,PETSC_TRUE,ierr)
         CALL MatMPIAIJSetPreallocation(dxde,2000,PETSC_NULL_INTEGER_ARRAY,2000,PETSC_NULL_INTEGER_ARRAY, ierr) !! DBDBDBDBDBDBDBDBDDBDB Large preallocation!
         CALL MatSetFromOptions(dxde, ierr)
         CALL MatSetUp(dxde,ierr)

         IF (ALLOCATED(DVDEBAR)) DEALLOCATE(DVDEBAR)
         ALLOCATE(DVDEBAR(SIZE))
         
         IF (ALLOCATED(DXDEBAR)) DEALLOCATE(DXDEBAR)
         ALLOCATE(DXDEBAR(SIZE))
      
      END IF



      !E = [0.d0, 0.d0, 0.d0]
      B = [0.d0, 0.d0, 0.d0]

      NEXTVERT = [2,3,1]
      EDGEINDEX = [1,1,2,2,3,3,4,4]

      NORMX = [ 1., -1., 0., 0. ]
      NORMY = [ 0., 0., 1., -1. ]

      XW = [ XMIN, XMAX, XMIN, XMAX ]
      YW = [ YMAX, YMIN, YMIN, YMAX ]
      ZW = [ 0., 0., 0., 0. ]

      BOUNDPOS = [ XMIN, XMAX, YMIN, YMAX ]

      ALLOCATE(REMOVE_PART(NP_PROC))
      
      ALLOCATE(LOCAL_BOUNDARY_COLL_COUNT(4*N_SPECIES))
      LOCAL_BOUNDARY_COLL_COUNT = 0
      ALLOCATE(LOCAL_WALL_COLL_COUNT(N_WALLS*N_SPECIES))
      LOCAL_WALL_COLL_COUNT = 0

      DO IP = 1, NP_PROC
         SPWT = SPECIES(part_adv(IP)%S_ID)%SPWT
         NCROSSINGS = 0
         REMOVE_PART(IP) = .FALSE.
         IC = part_adv(IP)%IC

         IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 1) THEN
            DVXDEX = 0.d0
            DVYDEX = 0.d0
            DVXDEY = 0.d0
            DVYDEY = 0.d0

            DXDEX = 0.d0
            DYDEX = 0.d0
            DXDEY = 0.d0
            DYDEY = 0.d0

            DTDEX = 0.d0
            DTDEY = 0.d0

            DTDEXPREC = 0.d0
            DTDEYPREC = 0.d0

            EBARIDX = -1
            NUMSTEPS = 0
         ELSE IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 2) THEN
            DXDEBAR = 0.d0
            DVDEBAR = 0.d0
            EBARIDX = -1
            NUMSTEPS = 0
         END IF


         ! ! Update velocity

         ! V_NEW(1) = part_adv(IP)%VX
         ! V_NEW(2) = part_adv(IP)%VY
         ! V_NEW(3) = part_adv(IP)%VZ

         ! IF (PIC_TYPE .NE. NONE) THEN
         !    !PHIBAR_FIELD = 0.d0
         !    !EBAR_FIELD = 0.d0
         !    CALL APPLY_E_FIELD(IP, E)
         !    !CALL APPLY_RF_E_FIELD(IP, E)
            


         !    V_OLD(1) = part_adv(IP)%VX
         !    V_OLD(2) = part_adv(IP)%VY
         !    V_OLD(3) = part_adv(IP)%VZ

         !    CALL UPDATE_VELOCITY_BORIS(part_adv(IP)%DTRIM, V_OLD, V_NEW, &
         !    SPECIES(part_adv(IP)%S_ID)%CHARGE, SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS, &
         !    E, B)

         !    ! Assign v^n to the particle, for simplicity
         !    !part_adv(IP)%VX = 0.5*(V_OLD(1) + V_NEW(1))
         !    !part_adv(IP)%VY = 0.5*(V_OLD(2) + V_NEW(2))
         !    !part_adv(IP)%VZ = 0.5*(V_OLD(3) + V_NEW(3))
         !    part_adv(IP)%VX = V_NEW(1)
         !    part_adv(IP)%VY = V_NEW(2)
         !    part_adv(IP)%VZ = V_NEW(3)
         ! END IF



         ! ! Forced electric field
         ! E = [3000.d0, 0.d0, 0.d0]
            


         ! V_OLD(1) = part_adv(IP)%VX
         ! V_OLD(2) = part_adv(IP)%VY
         ! V_OLD(3) = part_adv(IP)%VZ

         ! CALL UPDATE_VELOCITY_BORIS(DT, V_OLD, V_NEW, &
         ! SPECIES(part_adv(IP)%S_ID)%CHARGE, SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS, &
         ! E, B)

         ! ! Assign v^n to the particle, for simplicity
         ! !part_adv(IP)%VX = 0.5*(V_OLD(1) + V_NEW(1))
         ! !part_adv(IP)%VY = 0.5*(V_OLD(2) + V_NEW(2))
         ! !part_adv(IP)%VZ = 0.5*(V_OLD(3) + V_NEW(3))
         ! part_adv(IP)%VX = V_NEW(1)
         ! part_adv(IP)%VY = V_NEW(2)
         ! part_adv(IP)%VZ = V_NEW(3)

         ! ! End forced electric field.



         HASCOLLIDED = .FALSE.
         TOTDTCOLL = 0.
         DO WHILE (part_adv(IP)%DTRIM .GT. 0.) ! Repeat the procedure until step is done

            DTCOLL = part_adv(IP)%DTRIM ! Looking for collisions within the remaining time
            ! ______ ADVECTION ______
            IF (PIC_TYPE .NE. NONE) THEN
               E = EBAR_FIELD(:, 1, IC) ! CALL APPLY_E_FIELD(IP, E)
            ELSE
               E = 0.d0
            END IF
            !WRITE(*,*) 'Field on particle ', IP, ' on proc ', PROC_ID, ' in cell ', IC, ' is ', E

            IF (GRID_TYPE == UNSTRUCTURED) THEN
               !WRITE(*,*) 'Moving particle ', IP, ' for ', DTCOLL, ' s. Position: ', part_adv(IP)%X, part_adv(IP)%Y,&
               !' velocity: ', part_adv(IP)%VX, part_adv(IP)%VY
               ! For unstructured, we only need to check the boundaries of the cell.

               ! The new C-N procedure with uniform E field.
               IF (DIMS == 1) THEN
                  COLLTIMES = -1.d0
                  DO I = 1, 2
                     IF (PIC_TYPE .NE. NONE) THEN
                        ALPHA = 0.5*SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS* E(1)
                     ELSE
                        ALPHA = 0.d0
                     END IF

                     BETA = part_adv(IP)%VX

                     GAMMA = part_adv(IP)%X - U1D_GRID%NODE_COORDS(1, U1D_GRID%CELL_NODES(I,IC))

                     IF (ALPHA == 0.d0) THEN
                        COLLTIMES(2*(I-1) + 1) = - GAMMA/BETA
                     ELSE
                        DELTA = BETA*BETA - 4.0*ALPHA*GAMMA
                        IF (DELTA >= 0.d0) THEN
                           COLLTIMES(2*(I-1) + 1) = 0.5*(-BETA - SQRT(DELTA))/ALPHA
                           COLLTIMES(2*I) =         0.5*(-BETA + SQRT(DELTA))/ALPHA
                        END IF
                     END IF
                  END DO

                  ! Find which collision happens first.
                  DTCOLL = part_adv(IP)%DTRIM
                  BOUNDCOLL = -1
                  DO I = 1, 4
                     IF (COLLTIMES(I) > 0 .AND. COLLTIMES(I) <= DTCOLL) THEN


                        X_TEMP = part_adv(IP)%X
                        Y_TEMP = part_adv(IP)%Y
                        Z_TEMP = part_adv(IP)%Z

                        VX_TEMP = part_adv(IP)%VX
                        VY_TEMP = part_adv(IP)%VY
                        VZ_TEMP = part_adv(IP)%VZ

                        CALL MOVE_PARTICLE_CN(part_adv, IP, E, COLLTIMES(I))
                        J = EDGEINDEX(I)

                        ! ! A small check that we actually found an intersection.
                        ! CHECKVALUE = U3D_GRID%CELL_FACES_COEFFS(1,J,IC)*part_adv(IP)%X &
                        ! + U3D_GRID%CELL_FACES_COEFFS(2,J,IC)*part_adv(IP)%Y &
                        ! + U3D_GRID%CELL_FACES_COEFFS(3,J,IC)*part_adv(IP)%Z &
                        ! + U3D_GRID%CELL_FACES_COEFFS(4,J,IC)
                        ! IF (ABS(CHECKVALUE) > 1.0d-12) WRITE(*,*) 'Checkvalue too large! = ', CHECKVALUE
                        ! ! End of the small check.
                        
                        IF ((part_adv(IP)%VX*U1D_GRID%EDGE_NORMAL(1,J,IC)) > 0) THEN
                           DTCOLL = COLLTIMES(I)
                           BOUNDCOLL = J
                        END IF

                        part_adv(IP)%X = X_TEMP
                        part_adv(IP)%Y = Y_TEMP
                        part_adv(IP)%Z = Z_TEMP

                        part_adv(IP)%VX = VX_TEMP
                        part_adv(IP)%VY = VY_TEMP
                        part_adv(IP)%VZ = VZ_TEMP

                     END IF
                  END DO
               ELSE IF (DIMS == 2) THEN
                  COLLTIMES = -1.d0
                  DO I = 1, 3
                     J = NEXTVERT(I)
                     EDGE_X1 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(I,IC))
                     EDGE_Y1 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(I,IC))
                     EDGE_X2 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(J,IC))
                     EDGE_Y2 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(J,IC))
                     !IF (EDGE_X2 == EDGE_X1) THEN
                     !   COEFB = 0; COEFA = 1; COEFC = - EDGE_X1
                     !ELSE IF (EDGE_Y2 == EDGE_Y1) THEN
                     !   COEFA = 0; COEFB = 1; COEFC = - EDGE_Y1
                     !ELSE
                     !   COEFA = (EDGE_Y2-EDGE_Y1)
                     !   COEFB = (EDGE_X1-EDGE_X2)
                     !   COEFC = (EDGE_X2 - EDGE_X1) * EDGE_Y1 - (EDGE_Y2 - EDGE_Y1) * EDGE_X1
                     !   !COEFA = 1
                     !   !COEFB = (EDGE_X1-EDGE_X2)/(EDGE_Y2-EDGE_Y1)
                     !   !COEFC = - COEFB * EDGE_Y1 - EDGE_X1
                     !END IF

                     COEFA = (EDGE_Y2-EDGE_Y1)
                     COEFB = (EDGE_X1-EDGE_X2)
                     !COEFC = (EDGE_X2 - EDGE_X1) * EDGE_Y1 - (EDGE_Y2 - EDGE_Y1) * EDGE_X1
                     COEFC = EDGE_Y1*EDGE_X2 - EDGE_X1*EDGE_Y2

                     IF (PIC_TYPE .NE. NONE) THEN
                        ALPHA = 0.5*SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS* &
                              (COEFA*E(1) + COEFB*E(2))
                     ELSE
                        ALPHA = 0.d0
                     END IF

                     BETA = COEFA*part_adv(IP)%VX + COEFB*part_adv(IP)%VY
                     GAMMA = COEFA*part_adv(IP)%X + COEFB*part_adv(IP)%Y + COEFC

                     IF (ALPHA == 0.d0) THEN
                        COLLTIMES(2*(I-1) + 1) = - GAMMA/BETA
                     ELSE
                        DELTA = BETA*BETA - 4.0*ALPHA*GAMMA
                        IF (DELTA >= 0.d0) THEN
                           COLLTIMES(2*(I-1) + 1) = 0.5*(-BETA - SQRT(DELTA))/ALPHA
                           COLLTIMES(2*I) =         0.5*(-BETA + SQRT(DELTA))/ALPHA
                        END IF
                     END IF
                  END DO

                  ! Find which collision happens first.
                  DTCOLL = part_adv(IP)%DTRIM
                  BOUNDCOLL = -1
                  DO I = 1, 6
                     IF (COLLTIMES(I) > 0 .AND. COLLTIMES(I) < DTCOLL) THEN


                        X_TEMP = part_adv(IP)%X
                        Y_TEMP = part_adv(IP)%Y
                        Z_TEMP = part_adv(IP)%Z

                        VX_TEMP = part_adv(IP)%VX
                        VY_TEMP = part_adv(IP)%VY
                        VZ_TEMP = part_adv(IP)%VZ

                        CALL MOVE_PARTICLE_CN(part_adv, IP, E, COLLTIMES(I))
                        J = EDGEINDEX(I)


                        ! ! A small check that we actually found an intersection.

                        ! JJ = NEXTVERT(J)
                        ! EDGE_X1 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(J,IC))
                        ! EDGE_Y1 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(J,IC))
                        ! EDGE_X2 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(JJ,IC))
                        ! EDGE_Y2 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(JJ,IC))

                        ! COEFA = (EDGE_Y2-EDGE_Y1)
                        ! COEFB = (EDGE_X1-EDGE_X2)
                        ! COEFC = (EDGE_X2 - EDGE_X1) * EDGE_Y1 - (EDGE_Y2 - EDGE_Y1) * EDGE_X1
                        ! WRITE(*,*) (COEFA*part_adv(IP)%X + COEFB*part_adv(IP)%Y + COEFC)/(ABS(COEFA)+ABS(COEFB)+ABS(COEFC))
                        ! ! End of the small check.
                        
                        IF ((part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC)) > 0) THEN
                           ! Velocity pre-rotation points outwards.
                           DTCOLL = COLLTIMES(I)
                           BOUNDCOLL = J
                           IF (AXI) THEN
                              CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                              IF ((part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) &
                                 + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC)) < 0) THEN
                                 ! After rotation the velocity points back into the cell.
                                 ! We should move without applying the boundary conditions, and start again from there.
                                 BOUNDCOLL = 0
                                 !WRITE(*,*) 'This happened to particle with id ', part_adv(IP)%ID, ' and V dot N was ', &
                                 !(part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC))
                                 ! We should move without applying the boundary conditions, and start again from there.
                              END IF
                           END IF
                        ELSE
                           IF (AXI) THEN
                              CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                              IF ((part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) &
                                 + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC)) > 0) THEN
                                 ! After rotation the velocity points out of the cell.
                                 DTCOLL = COLLTIMES(I)
                                 BOUNDCOLL = J
                                 !WRITE(*,*) 'The opposite happened to particle with id ', part_adv(IP)%ID, ' and V dot N was ', &
                                 !(part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC))
                                 ! We should move without applying the boundary conditions, and start again from there.
                              END IF
                           END IF
                        END IF

                        part_adv(IP)%X = X_TEMP
                        part_adv(IP)%Y = Y_TEMP
                        part_adv(IP)%Z = Z_TEMP

                        part_adv(IP)%VX = VX_TEMP
                        part_adv(IP)%VY = VY_TEMP
                        part_adv(IP)%VZ = VZ_TEMP

                     END IF
                  END DO
               ELSE IF (DIMS == 3) THEN
                  COLLTIMES = -1.d0
                  DO I = 1, 4
                     IF (PIC_TYPE .NE. NONE) THEN
                        ALPHA = 0.5*SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS* &
                              (U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*E(1) &
                             + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*E(2) &
                             + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*E(3))
                     ELSE
                        ALPHA = 0.d0
                     END IF

                     BETA = U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*part_adv(IP)%VX &
                          + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*part_adv(IP)%VY &
                          + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*part_adv(IP)%VZ

                     GAMMA = U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*part_adv(IP)%X &
                           + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*part_adv(IP)%Y &
                           + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*part_adv(IP)%Z &
                           + U3D_GRID%CELL_FACES_COEFFS(4,I,IC)

                     IF (ALPHA == 0.d0) THEN
                        COLLTIMES(2*(I-1) + 1) = - GAMMA/BETA
                     ELSE
                        DELTA = BETA*BETA - 4.0*ALPHA*GAMMA
                        IF (DELTA >= 0.d0) THEN
                           COLLTIMES(2*(I-1) + 1) = 0.5*(-BETA - SQRT(DELTA))/ALPHA
                           COLLTIMES(2*I) =         0.5*(-BETA + SQRT(DELTA))/ALPHA
                        END IF
                     END IF
                  END DO

                  ! Find which collision happens first.
                  DTCOLL = part_adv(IP)%DTRIM
                  BOUNDCOLL = -1
                  DO I = 1, 8
                     IF (COLLTIMES(I) > 0 .AND. COLLTIMES(I) <= DTCOLL) THEN


                        X_TEMP = part_adv(IP)%X
                        Y_TEMP = part_adv(IP)%Y
                        Z_TEMP = part_adv(IP)%Z

                        VX_TEMP = part_adv(IP)%VX
                        VY_TEMP = part_adv(IP)%VY
                        VZ_TEMP = part_adv(IP)%VZ

                        CALL MOVE_PARTICLE_CN(part_adv, IP, E, COLLTIMES(I))
                        J = EDGEINDEX(I)

                        ! ! A small check that we actually found an intersection.
                        ! CHECKVALUE = U3D_GRID%CELL_FACES_COEFFS(1,J,IC)*part_adv(IP)%X &
                        ! + U3D_GRID%CELL_FACES_COEFFS(2,J,IC)*part_adv(IP)%Y &
                        ! + U3D_GRID%CELL_FACES_COEFFS(3,J,IC)*part_adv(IP)%Z &
                        ! + U3D_GRID%CELL_FACES_COEFFS(4,J,IC)
                        ! IF (ABS(CHECKVALUE) > 1.0d-12) WRITE(*,*) 'Checkvalue too large! = ', CHECKVALUE
                        ! ! End of the small check.
                        
                        IF ((part_adv(IP)%VX*U3D_GRID%FACE_NORMAL(1,J,IC) &
                           + part_adv(IP)%VY*U3D_GRID%FACE_NORMAL(2,J,IC) &
                           + part_adv(IP)%VZ*U3D_GRID%FACE_NORMAL(3,J,IC)) > 0) THEN
                           DTCOLL = COLLTIMES(I)
                           BOUNDCOLL = J
                        END IF

                        part_adv(IP)%X = X_TEMP
                        part_adv(IP)%Y = Y_TEMP
                        part_adv(IP)%Z = Z_TEMP

                        part_adv(IP)%VX = VX_TEMP
                        part_adv(IP)%VY = VY_TEMP
                        part_adv(IP)%VZ = VZ_TEMP

                     END IF
                  END DO
               END IF


               IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 1) THEN
                  ! Accumulate exact Jacobian of the motion
                  ! The particle hit the boundary of a cell.
                  ! It may cross to the neighboring cell, or if this is a domain boundary be reflected or absorbed.
                  ! The total time of the motion is less than dt (or the particle's initial dtrim) and depends on the path taken.

                  LOC = NUMSTEPS + 1
                  DO I = 1, NUMSTEPS
                     IF (EBARIDX(I) == IC-1) THEN
                        LOC = I
                        EXIT
                     END IF
                  END DO
                  IF (LOC == NUMSTEPS + 1) THEN
                     NUMSTEPS = LOC
                     EBARIDX(LOC) = IC-1
                  END IF

                  IF (NUMSTEPS > MAXNUMSTEPS) MAXNUMSTEPS = NUMSTEPS

                  QOM = SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS

                  IF (BOUNDCOLL > 0) THEN
                     DTADV = DTCOLL

                     I = BOUNDCOLL
                     J = NEXTVERT(I)
                     EDGE_X1 = U2D_GRID%NODE_COORDS(1,U2D_GRID%CELL_NODES(I,IC))
                     EDGE_Y1 = U2D_GRID%NODE_COORDS(2,U2D_GRID%CELL_NODES(I,IC))
                     EDGE_X2 = U2D_GRID%NODE_COORDS(1,U2D_GRID%CELL_NODES(J,IC))
                     EDGE_Y2 = U2D_GRID%NODE_COORDS(2,U2D_GRID%CELL_NODES(J,IC))

                     COEFA = (EDGE_Y2-EDGE_Y1)
                     COEFB = (EDGE_X1-EDGE_X2)
                     COEFC = EDGE_Y1*EDGE_X2 - EDGE_X1*EDGE_Y2

                     ALPHA = 0.5*QOM*(COEFA*E(1) + COEFB*E(2))
                     BETA = COEFA*part_adv(IP)%VX + COEFB*part_adv(IP)%VY
                     GAMMA = COEFA*part_adv(IP)%X + COEFB*part_adv(IP)%Y + COEFC
                     DALPHADEX = 0.d0
                     DALPHADEY = 0.d0
                     DALPHADEX(LOC) = 0.5*QOM*COEFA
                     DALPHADEY(LOC) = 0.5*QOM*COEFB
                     DBETADEX = COEFA*DVXDEX+COEFB*DVYDEX
                     DBETADEY = COEFA*DVXDEY+COEFB*DVYDEY
                     DGAMMADEX = COEFA*DXDEX+COEFB*DYDEX
                     DGAMMADEY = COEFA*DXDEY+COEFB*DYDEY
                     DTDEX = -(DALPHADEX*DTADV*DTADV + DBETADEX*DTADV + DGAMMADEX)/(2.*ALPHA*DTADV + BETA)
                     DTDEY = -(DALPHADEY*DTADV*DTADV + DBETADEY*DTADV + DGAMMADEY)/(2.*ALPHA*DTADV + BETA)
                  ELSE
                     DTADV = part_adv(IP)%DTRIM
                  END IF

                  DXDEX = DXDEX + DVXDEX*DTADV
                  DXDEY = DXDEY + DVXDEY*DTADV
                  DYDEX = DYDEX + DVYDEX*DTADV
                  DYDEY = DYDEY + DVYDEY*DTADV

                  DXDEX(LOC) = DXDEX(LOC) + 0.5*QOM*DTADV*DTADV
                  DYDEY(LOC) = DYDEY(LOC) + 0.5*QOM*DTADV*DTADV

                  NEWVX = part_adv(IP)%VX + QOM*E(1)*DTADV
                  NEWVY = part_adv(IP)%VY + QOM*E(2)*DTADV
                  IF (BOUNDCOLL > 0) THEN
                     DXDEX = DXDEX + NEWVX*DTDEX
                     DXDEY = DXDEY + NEWVX*DTDEY
                     DYDEX = DYDEX + NEWVY*DTDEX
                     DYDEY = DYDEY + NEWVY*DTDEY
                  ELSE
                     DXDEX = DXDEX - NEWVX*DTDEXPREC
                     DXDEY = DXDEY - NEWVX*DTDEYPREC
                     DYDEX = DYDEX - NEWVY*DTDEXPREC
                     DYDEY = DYDEY - NEWVY*DTDEYPREC
                  END IF

                  DTDEXPREC = DTDEXPREC + DTDEX
                  DTDEYPREC = DTDEYPREC + DTDEY

                  DVXDEX = DVXDEX + QOM*E(1)*DTDEX
                  DVYDEX = DVYDEX + QOM*E(2)*DTDEX
                  DVXDEY = DVXDEY + QOM*E(1)*DTDEY
                  DVYDEY = DVYDEY + QOM*E(2)*DTDEY

                  DVXDEX(LOC) = DVXDEX(LOC) + QOM*DTADV
                  DVYDEY(LOC) = DVYDEY(LOC) + QOM*DTADV

               ELSE IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 2) THEN
                  ! Accumulate approximate Jacobian of the motion
                  LOC = NUMSTEPS + 1
                  DO I = 1, NUMSTEPS
                     IF (EBARIDX(I) == IC-1) THEN
                        LOC = I
                        EXIT
                     END IF
                  END DO
                  IF (LOC == NUMSTEPS + 1) THEN
                     NUMSTEPS = LOC
                     EBARIDX(LOC) = IC-1
                  END IF
                  
                  IF (NUMSTEPS > MAXNUMSTEPS) MAXNUMSTEPS = NUMSTEPS

                  IF (BOUNDCOLL > 0) THEN
                     DTADV = DTCOLL
                  ELSE
                     DTADV = part_adv(IP)%DTRIM
                  END IF

                  DXDEBAR = DXDEBAR + DVDEBAR*DTCOLL
                  DXDEBAR(LOC) = DXDEBAR(LOC) &
                  + 0.5*SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS*DTADV*DTADV
                  DVDEBAR(LOC) = DVDEBAR(LOC) &
                  + SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS*DTADV
               END IF


               ! Do the advection
               IF (BOUNDCOLL > 0) THEN
                  CALL MOVE_PARTICLE_CN(part_adv, IP, E, DTCOLL)
                  IF (AXI .AND. DIMS == 2) CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                  part_adv(IP)%DTRIM = part_adv(IP)%DTRIM - DTCOLL

                  FLUIDBOUNDARY = .FALSE.
                  IF (DIMS == 1) THEN
                     NEIGHBOR = U1D_GRID%CELL_NEIGHBORS(BOUNDCOLL, IC)
                     IF (NEIGHBOR == -1) THEN
                        FLUIDBOUNDARY = .TRUE.
                     ELSE
                        NEIGHBORPG = U1D_GRID%CELL_PG(NEIGHBOR)
                        IF (NEIGHBORPG .NE. -1) THEN
                           IF (GRID_BC(NEIGHBORPG)%VOLUME_BC == SOLID) FLUIDBOUNDARY = .TRUE.
                        END IF
                     END IF

                     FACE_PG = U1D_GRID%CELL_EDGES_PG(BOUNDCOLL, IC)
                     FACE_NORMAL = U1D_GRID%EDGE_NORMAL(:,BOUNDCOLL,IC)
                     FACE_TANG1 = [0.d0, FACE_NORMAL(1), 0.d0]
                     FACE_TANG2 = [0.d0, 0.d0, 1.d0]
                  ELSE IF (DIMS == 2) THEN
                     NEIGHBOR = U2D_GRID%CELL_NEIGHBORS(BOUNDCOLL, IC)
                     IF (NEIGHBOR == -1) THEN
                        FLUIDBOUNDARY = .TRUE.
                     ELSE
                        NEIGHBORPG = U2D_GRID%CELL_PG(NEIGHBOR)
                        IF (NEIGHBORPG .NE. -1) THEN
                           IF (GRID_BC(NEIGHBORPG)%VOLUME_BC == SOLID) FLUIDBOUNDARY = .TRUE.
                        END IF
                     END IF

                     FACE_PG = U2D_GRID%CELL_EDGES_PG(BOUNDCOLL, IC)
                     FACE_NORMAL = U2D_GRID%EDGE_NORMAL(:,BOUNDCOLL,IC)
                     FACE_TANG1 = [-FACE_NORMAL(2), FACE_NORMAL(1), 0.d0]
                     FACE_TANG2 = [0.d0, 0.d0, 1.d0]
                  ELSE IF (DIMS == 3) THEN
                     NEIGHBOR = U3D_GRID%CELL_NEIGHBORS(BOUNDCOLL, IC)
                     IF (NEIGHBOR == -1) THEN
                        FLUIDBOUNDARY = .TRUE.
                     ELSE
                        NEIGHBORPG = U3D_GRID%CELL_PG(NEIGHBOR)
                        IF (NEIGHBORPG .NE. -1) THEN
                           IF (GRID_BC(NEIGHBORPG)%VOLUME_BC == SOLID) FLUIDBOUNDARY = .TRUE.
                        END IF
                     END IF
                     
                     FACE_PG = U3D_GRID%CELL_FACES_PG(BOUNDCOLL, IC)
                     FACE_NORMAL = U3D_GRID%FACE_NORMAL(:,BOUNDCOLL,IC)
                     FACE_TANG1 = U3D_GRID%FACE_TANG1(:,BOUNDCOLL,IC)
                     FACE_TANG2 = U3D_GRID%FACE_TANG2(:,BOUNDCOLL,IC)
                  END IF

                  ! Move to new cell
                  IF (FLUIDBOUNDARY) THEN
                     ! The particle is at the boundary of the domain
                     IF (FACE_PG .NE. -1) THEN

                        CHARGE = SPECIES(part_adv(IP)%S_ID)%CHARGE
                        IF (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC .AND. ABS(CHARGE) .GE. 1.d-6 .AND. FINAL) THEN
                           K = QE/(EPS0*EPS_SCALING**2)
                           IF (DIMS == 1) THEN
                              RHO_Q = K*CHARGE*FNUM*SPWT/(ZMAX-ZMIN)
                              DO I = 1, 2
                                 VP = U1D_GRID%CELL_NODES(I,IC)
                                 PSIP = U1D_GRID%BASIS_COEFFS(1,I,IC)*part_adv(IP)%X &
                                      + U1D_GRID%BASIS_COEFFS(2,I,IC)
                                 SURFACE_CHARGE(VP) = SURFACE_CHARGE(VP) + RHO_Q*PSIP
                              END DO
                           ELSE IF (DIMS == 2) THEN
                              RHO_Q = K*CHARGE*FNUM*SPWT/(ZMAX-ZMIN)
                              DO I = 1, 3
                                 VP = U2D_GRID%CELL_NODES(I,IC)
                                 PSIP = U2D_GRID%BASIS_COEFFS(1,I,IC)*part_adv(IP)%X &
                                      + U2D_GRID%BASIS_COEFFS(2,I,IC)*part_adv(IP)%Y &
                                      + U2D_GRID%BASIS_COEFFS(3,I,IC)
                                 SURFACE_CHARGE(VP) = SURFACE_CHARGE(VP) + RHO_Q*PSIP
                              END DO
                           ELSE IF (DIMS == 3) THEN
                              RHO_Q = K*CHARGE*FNUM*SPWT
                              DO I = 1, 4
                                 VP = U3D_GRID%CELL_NODES(I,IC)
                                 PSIP = U3D_GRID%BASIS_COEFFS(1,I,IC)*part_adv(IP)%X &
                                      + U3D_GRID%BASIS_COEFFS(2,I,IC)*part_adv(IP)%Y &
                                      + U3D_GRID%BASIS_COEFFS(3,I,IC)*part_adv(IP)%Z &
                                      + U3D_GRID%BASIS_COEFFS(4,I,IC)
                                 SURFACE_CHARGE(VP) = SURFACE_CHARGE(VP) + RHO_Q*PSIP
                              END DO
                           END IF
                        END IF

                        ! Apply particle boundary condition
                        IF (GRID_BC(FACE_PG)%PARTICLE_BC(part_adv(IP)%S_ID) == SPECULAR) THEN
                           IF (GRID_BC(FACE_PG)%REACT) THEN
                              CALL WALL_REACT(part_adv, IP, REMOVE_PART(IP))
                           END IF
                           
                           VDOTN = part_adv(IP)%VX*FACE_NORMAL(1) &
                                 + part_adv(IP)%VY*FACE_NORMAL(2) &
                                 + part_adv(IP)%VZ*FACE_NORMAL(3)
                           part_adv(IP)%VX = part_adv(IP)%VX - 2.*VDOTN*FACE_NORMAL(1)
                           part_adv(IP)%VY = part_adv(IP)%VY - 2.*VDOTN*FACE_NORMAL(2)
                           part_adv(IP)%VZ = part_adv(IP)%VZ - 2.*VDOTN*FACE_NORMAL(3)
                        ELSE IF (GRID_BC(FACE_PG)%PARTICLE_BC(part_adv(IP)%S_ID) == DIFFUSE) THEN
                           IF (GRID_BC(FACE_PG)%REACT) THEN
                              CALL WALL_REACT(part_adv, IP, REMOVE_PART(IP))
                           END IF

                           S_ID = part_adv(IP)%S_ID
                           WALL_TEMP = GRID_BC(FACE_PG)%WALL_TEMP
                           CALL MAXWELL(0.d0, 0.d0, 0.d0, &
                           WALL_TEMP, WALL_TEMP, WALL_TEMP, &
                           VDUMMY, V_TANG1, V_TANG2, SPECIES(S_ID)%MOLECULAR_MASS)

                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%ROTDOF, WALL_TEMP, EROT)
                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%VIBDOF, WALL_TEMP, EVIB)
                                          
                           V_PERP = FLX(0.d0, WALL_TEMP, SPECIES(S_ID)%MOLECULAR_MASS)


                           part_adv(IP)%VX = - V_PERP*FACE_NORMAL(1) &
                                             - V_TANG1*FACE_TANG1(1) &
                                             - V_TANG2*FACE_TANG2(1)
                           part_adv(IP)%VY = - V_PERP*FACE_NORMAL(2) &
                                             - V_TANG1*FACE_TANG1(2) &
                                             - V_TANG2*FACE_TANG2(2)
                           part_adv(IP)%VZ = - V_PERP*FACE_NORMAL(3) &
                                             - V_TANG1*FACE_TANG1(3) &
                                             - V_TANG2*FACE_TANG2(3)
                           
                           part_adv(IP)%EROT = EROT
                           part_adv(IP)%EVIB = EVIB

                        ELSE IF (GRID_BC(FACE_PG)%PARTICLE_BC(part_adv(IP)%S_ID) == CLL) THEN
                           IF (GRID_BC(FACE_PG)%REACT) THEN
                              CALL WALL_REACT(part_adv, IP, REMOVE_PART(IP))
                           END IF

                           VDOTN = part_adv(IP)%VX*FACE_NORMAL(1) &
                                 + part_adv(IP)%VY*FACE_NORMAL(2) &
                                 + part_adv(IP)%VZ*FACE_NORMAL(3)

                           TANG1(1) = part_adv(IP)%VX - VDOTN*FACE_NORMAL(1)
                           TANG1(2) = part_adv(IP)%VY - VDOTN*FACE_NORMAL(2)
                           TANG1(3) = part_adv(IP)%VZ - VDOTN*FACE_NORMAL(3)

                           TANG1 = TANG1/NORM2(TANG1)

                           TANG2 = CROSS(FACE_NORMAL, TANG1)

                           VDOTTANG1 = part_adv(IP)%VX*TANG1(1) &
                                     + part_adv(IP)%VY*TANG1(2) &
                                     + part_adv(IP)%VZ*TANG1(3)

                           S_ID = part_adv(IP)%S_ID
                           WALL_TEMP = GRID_BC(FACE_PG)%WALL_TEMP

                           VRM = SQRT(2.*KB*WALL_TEMP/SPECIES(S_ID)%MOLECULAR_MASS)

                           ! Normal velocity for the CLL model
                           RN = rf()
                           DO WHILE (RN < 1.0D-13)
                              RN = rf()
                           END DO
                           R1 = SQRT(-GRID_BC(FACE_PG)%ACC_N*LOG(RN))
                           THETA1 = 2.*PI*rf()
                           DOT_NORM = VDOTN/VRM * SQRT(1 - GRID_BC(FACE_PG)%ACC_N)
                           V_PERP = VRM * SQRT(R1*R1 + DOT_NORM*DOT_NORM + 2.*R1*DOT_NORM*COS(THETA1))

                           ! Tangential velocity for the CLL model
                           RN = rf()
                           DO WHILE (RN < 1.0D-13)
                              RN = rf()
                           END DO         
                           R2 = SQRT(-GRID_BC(FACE_PG)%ACC_T*LOG(RN))
                           THETA2 = 2.*PI*rf()
                           VTANGENT = VDOTTANG1/VRM * SQRT(1 - GRID_BC(FACE_PG)%ACC_T)
                           V_TANG1 = VRM * (VTANGENT + R2 * COS(THETA2))
                           V_TANG2 = VRM * R2 * SIN(THETA2)

                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%ROTDOF, WALL_TEMP, EROT)
                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%VIBDOF, WALL_TEMP, EVIB)

                           part_adv(IP)%VX = V_PERP*FACE_NORMAL(1) &
                                           + V_TANG1*TANG1(1) &
                                           + V_TANG2*TANG2(1)
                           part_adv(IP)%VY = V_PERP*FACE_NORMAL(2) &
                                           + V_TANG1*TANG1(2) &
                                           + V_TANG2*TANG2(2)
                           part_adv(IP)%VZ = V_PERP*FACE_NORMAL(3) &
                                           + V_TANG1*TANG1(3) &
                                           + V_TANG2*TANG2(3)
                           
                           part_adv(IP)%EROT = EROT
                           part_adv(IP)%EVIB = EVIB

                        ELSE
                           REMOVE_PART(IP) = .TRUE.
                           part_adv(IP)%DTRIM = 0.d0
                        END IF
                     ELSE
                        REMOVE_PART(IP) = .TRUE.
                        part_adv(IP)%DTRIM = 0.d0
                     END IF
                  ELSE
                     ! The particle is crossing to another cell
                     part_adv(IP)%IC = NEIGHBOR
                     IC = NEIGHBOR
                     NCROSSINGS = NCROSSINGS + 1
                     !WRITE(*,*) 'moved particle to cell: ', IC
                  END IF
               ELSE IF (BOUNDCOLL == 0) THEN
                  CALL MOVE_PARTICLE_CN(part_adv, IP, E, DTCOLL)
                  IF (AXI .AND. DIMS == 2) CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                  part_adv(IP)%DTRIM = part_adv(IP)%DTRIM - DTCOLL
               ELSE
                  ! The particle stays within the current cell. End of the motion.
                  CALL MOVE_PARTICLE_CN(part_adv, IP, E, part_adv(IP)%DTRIM)
                  IF (AXI .AND. DIMS == 2) CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                  part_adv(IP)%DTRIM = 0.d0
               END IF
            
            ELSE
               CALL ERROR_ABORT('Error! C-N mover only implemented for unstructured grids.')
            END IF
            
            ! IF (tID == 4 .AND. FINAL) THEN
            !    WRITE(66332,*) NCROSSINGS, NUMSTEPS
            ! END IF

         END DO ! WHILE (DTRIM .GT. 0.)

            ! _______ APPLY Z PERIODIC BCs ________

            ! Z we should be able to do this a posteriori (remember it could be more than one depth length out!)
         IF (BOOL_Z_PERIODIC) THEN
         
            DO WHILE (part_adv(IP)%Z .GT. ZMAX)
               part_adv(IP)%Z = ZMIN + (part_adv(IP)%Z - ZMAX)
            END DO
            DO WHILE (part_adv(IP)%Z .LT. ZMIN) 
               part_adv(IP)%Z = ZMAX + (part_adv(IP)%Z - ZMIN)
            END DO
      
         END IF 

         part_adv(IP)%DTRIM = DT ! For the next timestep.


         ! IF (COMPUTE_JACOBIAN) THEN

         !    DXDEBAR = DXDEBAR * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
         !    COUNTER = 0
         !    DO I = 1, U2D_GRID%NUM_CELLS
         !       IF (DXDEBAR(I) .NE. 0.d0) COUNTER = COUNTER + 1
         !    END DO
         !    IF (ALLOCATED(COLINDICES)) DEALLOCATE(COLINDICES)
         !    IF (ALLOCATED(DXDEBAR_NZ)) DEALLOCATE(DXDEBAR_NZ)
         !    ALLOCATE(COLINDICES(COUNTER))
         !    ALLOCATE(DXDEBAR_NZ(COUNTER))
         !    J = 1
         !    DO I = 1, U2D_GRID%NUM_CELLS
         !       IF (DXDEBAR(I) .NE. 0.d0) THEN
         !          COLINDICES(J) = I - 1
         !          DXDEBAR_NZ(J) = DXDEBAR(I)
         !          J = J + 1
         !       END IF
         !    END DO
         !    IF (COUNTER > 0) THEN
         !       CALL MatSetValues(dxde,1,IC-1,COUNTER,COLINDICES,DXDEBAR_NZ,ADD_VALUES,ierr)
         !    END IF
         !    ! Tutto qui. Il resto fuori dal loop particelle.
         ! END IF


         IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 1) THEN

            DXDEX = DXDEX * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
            DXDEY = DXDEY * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
            DYDEX = DYDEX * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
            DYDEY = DYDEY * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
            !CALL MatSetValues(jac,1,IC-1,NUMSTEPS,EBARIDX,DXDEBAR,ADD_VALUES,ierr)
            DO I = 1, NUMSTEPS
               CALL MatSetValue(dxdexmat,IC-1,EBARIDX(I),DXDEX(I),ADD_VALUES,ierr)
               CALL MatSetValue(dxdeymat,IC-1,EBARIDX(I),DXDEY(I),ADD_VALUES,ierr)
               CALL MatSetValue(dydexmat,IC-1,EBARIDX(I),DYDEX(I),ADD_VALUES,ierr)
               CALL MatSetValue(dydeymat,IC-1,EBARIDX(I),DYDEY(I),ADD_VALUES,ierr)
            END DO
            ! Tutto qui. Il resto fuori dal loop particelle.
         ELSE IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 2) THEN
            DXDEBAR = DXDEBAR * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
            !CALL MatSetValues(jac,1,IC-1,NUMSTEPS,EBARIDX,DXDEBAR,ADD_VALUES,ierr)
            DO I = 1, NUMSTEPS
               CALL MatSetValue(dxde,IC-1,EBARIDX(I),DXDEBAR(I),ADD_VALUES,ierr)
            END DO

         END IF

      END DO ! End loop: DO IP = 1,NP_PROC

      !WRITE(*,*) 'Max number of steps on proc ', PROC_ID, ' = ', MAXNUMSTEPS


      IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 1) THEN

         CALL MatAssemblyBegin(dxdexmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyBegin(dxdeymat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyBegin(dydexmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyBegin(dydeymat,MAT_FINAL_ASSEMBLY,ierr)

         CALL MatAssemblyEnd(dxdexmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(dxdeymat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(dydexmat,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(dydeymat,MAT_FINAL_ASSEMBLY,ierr)

         !CALL PetscViewerDrawOpen(PETSC_COMM_WORLD,PETSC_NULL_CHARACTER, &
         !                         PETSC_NULL_CHARACTER,0,0,684,684,viewer,ierr)
         !CALL MatView(dxde,viewer,ierr)
         !CALL PetscSleep(5.d0,ierr)

         !CALL PetscViewerASCIIOpen(PETSC_COMM_WORLD,'mat.output',viewer,ierr)
         !CALL MatView(dxde,viewer,ierr)
         !CALL PetscSleep(5.d0,ierr)
         !CALL PetscViewerDestroy(viewer,ierr)
   
         CALL MatGetOwnershipRange(dxdexmat,first_row,last_row,ierr)

         IF (DIMS == 2) THEN
            DO I = first_row, last_row-1
               CALL MatGetRow(dxdexmat,I,ncols,cols,dxdexvals,ierr)
               NCOLSXX = ncols
               ALLOCATE(COLSXX, SOURCE=cols)
               ALLOCATE(DXDEXV, SOURCE=dxdexvals)
               CALL MatRestoreRow(dxdexmat,I,ncols,cols,dxdexvals,ierr)
               
               CALL MatGetRow(dxdeymat,I,ncols,cols,dxdeyvals,ierr)
               NCOLSXY = ncols
               ALLOCATE(COLSXY, SOURCE=cols)
               ALLOCATE(DXDEYV, SOURCE=dxdeyvals)
               CALL MatRestoreRow(dxdeymat,I,ncols,cols,dxdeyvals,ierr)

               CALL MatGetRow(dydexmat,I,ncols,cols,dydexvals,ierr)
               NCOLSYX = ncols
               ALLOCATE(COLSYX, SOURCE=cols)
               ALLOCATE(DYDEXV, SOURCE=dydexvals)
               CALL MatRestoreRow(dydexmat,I,ncols,cols,dydexvals,ierr)

               CALL MatGetRow(dydeymat,I,ncols,cols,dydeyvals,ierr)
               NCOLSYY = ncols
               ALLOCATE(COLSYY, SOURCE=cols)
               ALLOCATE(DYDEYV, SOURCE=dydeyvals)
               CALL MatRestoreRow(dydeymat,I,ncols,cols,dydeyvals,ierr)

               
               !WRITE(*,*) 'Row ', I, ' ncols ', ncols, ' cols ', cols, ' vals ', vals, ' ierr ', ierr
               ! MatGetRow(Mat A,PetscInt row, PetscInt *ncols,const PetscInt (*cols)[],const PetscScalar (*vals)[]);

               V1I = U2D_GRID%CELL_NODES(1,I+1)
               V2I = U2D_GRID%CELL_NODES(2,I+1)
               V3I = U2D_GRID%CELL_NODES(3,I+1)

               DPSI1DX = U2D_GRID%BASIS_COEFFS(1,1,I+1)
               DPSI2DX = U2D_GRID%BASIS_COEFFS(1,2,I+1)
               DPSI3DX = U2D_GRID%BASIS_COEFFS(1,3,I+1)
               DPSI1DY = U2D_GRID%BASIS_COEFFS(2,1,I+1)
               DPSI2DY = U2D_GRID%BASIS_COEFFS(2,2,I+1)
               DPSI3DY = U2D_GRID%BASIS_COEFFS(2,3,I+1)

               DO JJ = 1, NCOLSXX
                  J = COLSXX(JJ)

                  V1J = U2D_GRID%CELL_NODES(1,J+1)
                  V2J = U2D_GRID%CELL_NODES(2,J+1)
                  V3J = U2D_GRID%CELL_NODES(3,J+1)

                  DPSJ1DX = U2D_GRID%BASIS_COEFFS(1,1,J+1)
                  DPSJ2DX = U2D_GRID%BASIS_COEFFS(1,2,J+1)
                  DPSJ3DX = U2D_GRID%BASIS_COEFFS(1,3,J+1)
                  DPSJ1DY = U2D_GRID%BASIS_COEFFS(2,1,J+1)
                  DPSJ2DY = U2D_GRID%BASIS_COEFFS(2,2,J+1)
                  DPSJ3DY = U2D_GRID%BASIS_COEFFS(2,3,J+1)
   
                  VALXX = - DXDEXV(JJ)/EPS0/(ZMAX-ZMIN)*FNUM*SPWT
                  VALXY = - DXDEYV(JJ)/EPS0/(ZMAX-ZMIN)*FNUM*SPWT
                  VALYX = - DYDEXV(JJ)/EPS0/(ZMAX-ZMIN)*FNUM*SPWT
                  VALYY = - DYDEYV(JJ)/EPS0/(ZMAX-ZMIN)*FNUM*SPWT

                  IF (.NOT. IS_DIRICHLET(V1I-1)) THEN
                     CALL MatSetValue(jac,V1I-1,V1J-1,VALXX*DPSI1DX*DPSJ1DX + VALXY*DPSI1DX*DPSJ1DY + &
                                                      VALYX*DPSI1DY*DPSJ1DX + VALYY*DPSI1DY*DPSJ1DY,ADD_VALUES,ierr)
                     CALL MatSetValue(jac,V1I-1,V2J-1,VALXX*DPSI1DX*DPSJ2DX + VALXY*DPSI1DX*DPSJ2DY + &
                                                      VALYX*DPSI1DY*DPSJ2DX + VALYY*DPSI1DY*DPSJ2DY,ADD_VALUES,ierr)
                     CALL MatSetValue(jac,V1I-1,V3J-1,VALXX*DPSI1DX*DPSJ3DX + VALXY*DPSI1DX*DPSJ3DY + &
                                                      VALYX*DPSI1DY*DPSJ3DX + VALYY*DPSI1DY*DPSJ3DY,ADD_VALUES,ierr)
                  END IF
                  IF (.NOT. IS_DIRICHLET(V2I-1)) THEN
                     CALL MatSetValue(jac,V2I-1,V1J-1,VALXX*DPSI2DX*DPSJ1DX + VALXY*DPSI2DX*DPSJ1DY + &
                                                      VALYX*DPSI2DY*DPSJ1DX + VALYY*DPSI2DY*DPSJ1DY,ADD_VALUES,ierr)
                     CALL MatSetValue(jac,V2I-1,V2J-1,VALXX*DPSI2DX*DPSJ2DX + VALXY*DPSI2DX*DPSJ2DY + &
                                                      VALYX*DPSI2DY*DPSJ2DX + VALYY*DPSI2DY*DPSJ2DY,ADD_VALUES,ierr)
                     CALL MatSetValue(jac,V2I-1,V3J-1,VALXX*DPSI2DX*DPSJ3DX + VALXY*DPSI2DX*DPSJ3DY + &
                                                      VALYX*DPSI2DY*DPSJ3DX + VALYY*DPSI2DY*DPSJ3DY,ADD_VALUES,ierr)
                  END IF
                  IF (.NOT. IS_DIRICHLET(V3I-1)) THEN
                     CALL MatSetValue(jac,V3I-1,V1J-1,VALXX*DPSI3DX*DPSJ1DX + VALXY*DPSI3DX*DPSJ1DY + &
                                                      VALYX*DPSI3DY*DPSJ1DX + VALYY*DPSI3DY*DPSJ1DY,ADD_VALUES,ierr)
                     CALL MatSetValue(jac,V3I-1,V2J-1,VALXX*DPSI3DX*DPSJ2DX + VALXY*DPSI3DX*DPSJ2DY + &
                                                      VALYX*DPSI3DY*DPSJ2DX + VALYY*DPSI3DY*DPSJ2DY,ADD_VALUES,ierr)
                     CALL MatSetValue(jac,V3I-1,V3J-1,VALXX*DPSI3DX*DPSJ3DX + VALXY*DPSI3DX*DPSJ3DY + &
                                                      VALYX*DPSI3DY*DPSJ3DX + VALYY*DPSI3DY*DPSJ3DY,ADD_VALUES,ierr)
                  END IF

               END DO

               DEALLOCATE(COLSXX)
               DEALLOCATE(COLSXY)
               DEALLOCATE(COLSYX)
               DEALLOCATE(COLSYY)
               DEALLOCATE(DXDEXV)
               DEALLOCATE(DXDEYV)
               DEALLOCATE(DYDEXV)
               DEALLOCATE(DYDEYV)

            END DO
         ELSE IF (DIMS == 3) THEN
            CALL ERROR_ABORT('Not supported!')   
         END IF

         CALL MatDestroy(dxdexmat,ierr)
         CALL MatDestroy(dxdeymat,ierr)
         CALL MatDestroy(dydexmat,ierr)
         CALL MatDestroy(dydeymat,ierr)

      ELSE IF (COMPUTE_JACOBIAN .AND. JACOBIAN_TYPE == 2) THEN


         CALL MatAssemblyBegin(dxde,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(dxde,MAT_FINAL_ASSEMBLY,ierr)

         !CALL PetscViewerDrawOpen(PETSC_COMM_WORLD,PETSC_NULL_CHARACTER, &
         !                         PETSC_NULL_CHARACTER,0,0,684,684,viewer,ierr)
         !CALL MatView(dxde,viewer,ierr)
         !CALL PetscSleep(5.d0,ierr)

         !CALL PetscViewerASCIIOpen(PETSC_COMM_WORLD,'mat.output',viewer,ierr)
         !CALL MatView(dxde,viewer,ierr)
         !CALL PetscSleep(5.d0,ierr)
         !CALL PetscViewerDestroy(viewer,ierr)
   
         CALL MatGetOwnershipRange(dxde,first_row,last_row,ierr)

         IF (DIMS == 1) THEN
            DO I = first_row, last_row-1
               CALL MatGetRow(dxde,I,ncols,cols,vals,ierr)

               DO JJ = 1, ncols
                  J = cols(JJ)

                  VAL = - vals(JJ)/EPS0/(YMAX-YMIN)/(ZMAX-ZMIN)*FNUM*SPWT
                  DO NI = 1, 2
                     VNI = U1D_GRID%CELL_NODES(NI,I+1)
                     IF (.NOT. IS_DIRICHLET(VNI - 1)) THEN
                        DO NJ = 1, 2
                           VNJ = U1D_GRID%CELL_NODES(NJ,J+1)
                           CALL MatSetValue(jac,VNI-1,VNJ-1,VAL* &
                            (U1D_GRID%BASIS_COEFFS(1,NI,I+1)*U1D_GRID%BASIS_COEFFS(1,NJ,J+1)),ADD_VALUES,ierr)
                        END DO
                     END IF
                  END DO

               END DO

               CALL MatRestoreRow(dxde,I,ncols,cols,vals,ierr)

            END DO
         ELSE IF (DIMS == 2) THEN
            DO I = first_row, last_row-1
               CALL MatGetRow(dxde,I,ncols,cols,vals,ierr)

               DO JJ = 1, ncols
                  J = cols(JJ)

                  VAL = - vals(JJ)/EPS0/(ZMAX-ZMIN)*FNUM*SPWT
                  DO NI = 1, 3
                     VNI = U2D_GRID%CELL_NODES(NI,I+1)
                     IF (.NOT. IS_DIRICHLET(VNI - 1)) THEN
                        DO NJ = 1, 3
                           VNJ = U2D_GRID%CELL_NODES(NJ,J+1)
                           CALL MatSetValue(jac,VNI-1,VNJ-1,VAL* &
                            (U2D_GRID%BASIS_COEFFS(1,NI,I+1)*U2D_GRID%BASIS_COEFFS(1,NJ,J+1) &
                           + U2D_GRID%BASIS_COEFFS(2,NI,I+1)*U2D_GRID%BASIS_COEFFS(2,NJ,J+1)),ADD_VALUES,ierr)
                        END DO
                     END IF
                  END DO

               END DO

               CALL MatRestoreRow(dxde,I,ncols,cols,vals,ierr)

            END DO
         ELSE IF (DIMS == 3) THEN
            DO I = first_row, last_row-1
               CALL MatGetRow(dxde,I,ncols,cols,vals,ierr)
   
               DO JJ = 1, ncols
                  J = cols(JJ)

                  VAL = - vals(JJ)/EPS0*FNUM*SPWT
                  DO NI = 1, 4
                     VNI = U3D_GRID%CELL_NODES(NI,I+1)
                     IF (.NOT. IS_DIRICHLET(VNI - 1)) THEN
                        DO NJ = 1, 4
                           VNJ = U3D_GRID%CELL_NODES(NJ,J+1)
                           CALL MatSetValue(jac,VNI-1,VNJ-1,VAL* &
                            (U3D_GRID%BASIS_COEFFS(1,NI,I+1)*U3D_GRID%BASIS_COEFFS(1,NJ,J+1) &
                           + U3D_GRID%BASIS_COEFFS(2,NI,I+1)*U3D_GRID%BASIS_COEFFS(2,NJ,J+1) &
                           + U3D_GRID%BASIS_COEFFS(3,NI,I+1)*U3D_GRID%BASIS_COEFFS(3,NJ,J+1)),ADD_VALUES,ierr)
                        END DO
                     END IF
                  END DO
   
               END DO
   
               CALL MatRestoreRow(dxde,I,ncols,cols,vals,ierr)
   
            END DO
   
         END IF

         ! CALL MatAssemblyBegin(jac,MAT_FINAL_ASSEMBLY,ierr)
         ! CALL MatAssemblyEnd(jac,MAT_FINAL_ASSEMBLY,ierr)

         !CALL MatMatMult(drhodxx,dxde,MAT_INITIAL_MATRIX,PETSC_DEFAULT,drhodex,ierr)
         !CALL MatMatMult(drhodex,dexdphi,MAT_INITIAL_MATRIX,PETSC_DEFAULT,drhodphi,ierr)

         CALL MatDestroy(dxde,ierr)

      END IF

      ! ==============
      ! ========= Now remove part_adv that are out of the domain and reorder the array. 
      ! ========= Do this in the end of the advection step, since reordering the array 
      ! ========= mixes the part_adv.
      ! ==============
      IF (FINAL) THEN
         IP = NP_PROC
         DO WHILE (IP .GE. 1)

            ! Is particle IP out of the domain? Then remove it!
            IF (REMOVE_PART(IP)) THEN
               CALL REMOVE_PARTICLE_ARRAY(IP, part_adv, NP_PROC)
            ELSE IF (GRID_TYPE .NE. UNSTRUCTURED) THEN
               CALL CELL_FROM_POSITION(part_adv(IP)%X, part_adv(IP)%Y, IC)
               OLD_IC = part_adv(IP)%IC
               part_adv(IP)%IC = IC
               ! If cell-based particle weight has changed,
               IF (BOOL_RADIAL_WEIGHTING .AND. (IC .NE. OLD_IC)) THEN
                  WEIGHT_RATIO = CELL_FNUM(OLD_IC)/CELL_FNUM(IC)
                  ! If the weight has increased, the particle may be removed
                  IF (WEIGHT_RATIO .LT. 1.d0) THEN
                     rfp = rf()
                     IF (WEIGHT_RATIO .LT. rfp) CALL REMOVE_PARTICLE_ARRAY(IP, part_adv, NP_PROC)
                  ELSE IF (WEIGHT_RATIO .GT. 1.d0) THEN
                  ! If the weight has decreased, more part_adv may be added
                     rfp = rf()
                     DO WHILE ((WEIGHT_RATIO - 1.) .GT. rfp)
                        CALL INIT_PARTICLE(part_adv(IP)%X, part_adv(IP)%Y, part_adv(IP)%Z, &
                        part_adv(IP)%VX, part_adv(IP)%VY,part_adv(IP)%VZ, &
                        part_adv(IP)%EROT,part_adv(IP)%EVIB,part_adv(IP)%S_ID,IC,DT,NEWparticle)
                        CALL ADD_PARTICLE_ARRAY(NEWparticle, NP_PROC, part_adv)
                        WEIGHT_RATIO = WEIGHT_RATIO - 1.
                     END DO
                  END IF
               END IF
            END IF

            IP = IP - 1

         END DO
      END IF
      DEALLOCATE(REMOVE_PART)


      IF (FINAL) THEN
         ! Tally surface collisions from all processes
         CALL MPI_REDUCE(LOCAL_BOUNDARY_COLL_COUNT, BOUNDARY_COLL_COUNT, 4*N_SPECIES, MPI_INTEGER, MPI_SUM, 0, &
         MPI_COMM_WORLD, ierr)

         CALL MPI_REDUCE(LOCAL_WALL_COLL_COUNT, WALL_COLL_COUNT, N_WALLS*N_SPECIES, MPI_INTEGER, MPI_SUM, 0, &
         MPI_COMM_WORLD, ierr)
      END IF

      DEALLOCATE(LOCAL_BOUNDARY_COLL_COUNT)
      DEALLOCATE(LOCAL_WALL_COLL_COUNT)

      ! IF (tID == 4 .AND. FINAL) THEN
      !    CLOSE(66332)
      ! END IF
      
      !CALL VecDestroy(dxdexvals,ierr)
      !CALL VecDestroy(dxdeyvals,ierr)
      !CALL VecDestroy(dydexvals,ierr)
      !CALL VecDestroy(dydeyvals,ierr)
      !CALL VecDestroy(vals,ierr)
      !CALL VecDestroy(cols,ierr)


   END SUBROUTINE ADVECT_CN


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE MOVE_PARTICLE_CN -> Move the particles !!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE MOVE_PARTICLE_CN(part_adv, IP, E, TIME)

      ! Moves particle with index IP for time TIME.
      ! For now simply rectilinear movement, will have to include Lorentz's force

      IMPLICIT NONE

      INTEGER, INTENT(IN)      :: IP
      REAL(KIND=8), DIMENSION(3), INTENT(IN) :: E
      REAL(KIND=8), INTENT(IN) :: TIME
      REAL(KIND=8), DIMENSION(3) :: ACC
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: part_adv


      ! IF (part_adv(IP)%Z .NE. 0.d0) WRITE(*,*) 'Particle Z coordinate was not zero but ', part_adv(IP)%Z

      ACC = E*SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS

      part_adv(IP)%X = part_adv(IP)%X + part_adv(IP)%VX*TIME + 0.5*ACC(1)*TIME*TIME
      part_adv(IP)%Y = part_adv(IP)%Y + part_adv(IP)%VY*TIME + 0.5*ACC(2)*TIME*TIME
      part_adv(IP)%Z = part_adv(IP)%Z + part_adv(IP)%VZ*TIME + 0.5*ACC(3)*TIME*TIME

      part_adv(IP)%VX = part_adv(IP)%VX + ACC(1) * TIME
      part_adv(IP)%VY = part_adv(IP)%VY + ACC(2) * TIME
      part_adv(IP)%VZ = part_adv(IP)%VZ + ACC(3) * TIME

   END SUBROUTINE MOVE_PARTICLE_CN


   SUBROUTINE AXI_ROTATE_VELOCITY(part_adv, IP)

      IMPLICIT NONE

      INTEGER, INTENT(IN)      :: IP
      REAL(KIND=8) :: R, COSTHETA, SINTHETA, VY, VZ
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: part_adv
               
      R = SQRT((part_adv(IP)%Y)**2 + (part_adv(IP)%Z)**2)
      ! Rotate velocity vector back to x-y plane.
      SINTHETA = part_adv(IP)%Z / R
      COSTHETA = SIGN(SQRT(1.-SINTHETA*SINTHETA), part_adv(IP)%Y)

      part_adv(IP)%Z = 0.d0

      VZ = part_adv(IP)%VZ
      VY = part_adv(IP)%VY
      part_adv(IP)%VZ = COSTHETA*VZ - SINTHETA*VY
      part_adv(IP)%VY = SINTHETA*VZ + COSTHETA*VY

   END SUBROUTINE AXI_ROTATE_VELOCITY
 

   SUBROUTINE APPLY_E_FIELD(JP, E)

      IMPLICIT NONE

      REAL(KIND=8), DIMENSION(3), INTENT(OUT) :: E
      INTEGER, INTENT(IN) :: JP
      REAL(KIND=8), DIMENSION(4) :: WEIGHTS
      INTEGER, DIMENSION(4) :: INDICES, INDI, INDJ

      IF (GRID_TYPE == UNSTRUCTURED) THEN
         IF (PIC_TYPE == SEMIIMPLICIT .OR. PIC_TYPE == FULLYIMPLICIT) THEN
            E = EBAR_FIELD(:, 1, particles(JP)%IC)
         ELSE
            E = E_FIELD(:, 1, particles(JP)%IC)
         END IF
      ELSE

         CALL COMPUTE_WEIGHTS(JP, WEIGHTS, INDICES, INDI, INDJ)
         IF (DIMS == 2) THEN
            E = WEIGHTS(1)*E_FIELD(:, INDJ(1), INDI(1)) + &
                WEIGHTS(2)*E_FIELD(:, INDJ(2), INDI(2)) + &
                WEIGHTS(3)*E_FIELD(:, INDJ(3), INDI(3)) + &
                WEIGHTS(4)*E_FIELD(:, INDJ(4), INDI(4))
         ELSE
            E = WEIGHTS(1)*E_FIELD(:, INDJ(1), INDI(1)) + &
                WEIGHTS(2)*E_FIELD(:, INDJ(2), INDI(2))
         END IF

      END IF
   END SUBROUTINE APPLY_E_FIELD



   SUBROUTINE APPLY_B_FIELD(JP, B)

      IMPLICIT NONE

      REAL(KIND=8), DIMENSION(3), INTENT(OUT) :: B
      INTEGER, INTENT(IN) :: JP
      INTEGER :: J, VJ, IC
      REAL(KIND=8) :: PSIJ

      IC = particles(JP)%IC
      B = 0.d0
      IF (GRID_TYPE == UNSTRUCTURED) THEN
         DO J = 1, 3
            VJ = U2D_GRID%CELL_NODES(J, IC)
            PSIJ = particles(JP)%X*U2D_GRID%BASIS_COEFFS(1,J,IC) &
                 + particles(JP)%Y*U2D_GRID%BASIS_COEFFS(2,J,IC) &
                 + U2D_GRID%BASIS_COEFFS(3,J,IC)
            B = B + B_FIELD(:, 1, VJ)*PSIJ
         END DO
      END IF


   END SUBROUTINE APPLY_B_FIELD



   SUBROUTINE APPLY_RF_EB_FIELD(part_adv, JP, E, B)

      IMPLICIT NONE

      REAL(KIND=8), DIMENSION(3), INTENT(INOUT) :: E, B
      INTEGER, INTENT(IN) :: JP
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: part_adv

      REAL(KIND=8) :: RF_XMIN, RF_XMAX, RF_YMAX
      REAL(KIND=8) :: RF_FREQ, NOVERL, EMAG, RP
      REAL(KIND=8) :: PARTICLE_CHARGE, SPWT

      RF_XMIN = -0.08d0
      RF_XMAX = -0.055d0
      RF_YMAX = 0.015d0

      RF_FREQ = 13.56d6
      NOVERL = 250.d0 ! Number of coil turns per meter

      PARTICLE_CHARGE = QE*SPECIES(part_adv(JP)%S_ID)%CHARGE
      SPWT = SPECIES(part_adv(JP)%S_ID)%SPWT

      IF (DIMS == 2) THEN
         IF (part_adv(JP)%X > RF_XMIN .AND. part_adv(JP)%X < RF_XMAX .AND. part_adv(JP)%Y < RF_YMAX) THEN
            EMAG = MU0*PI*RF_FREQ*NOVERL*COIL_CURRENT * part_adv(JP)%Y * COS(2*PI*RF_FREQ*tID*DT)
            E(3) = E(3) - EMAG

            FIELD_POWER = FIELD_POWER + FNUM*SPWT * PARTICLE_CHARGE * (part_adv(JP)%VZ*EMAG)

            B(1) = B(1) + MU0*NOVERL*COIL_CURRENT * SIN(2*PI*RF_FREQ*tID*DT)
         END IF
      ELSE IF (DIMS == 3) THEN
         IF (part_adv(JP)%X > -0.015 .AND. part_adv(JP)%X < 0) THEN
            RP = SQRT(part_adv(JP)%Y**2+part_adv(JP)%Z**2)
            EMAG = MU0*PI*RF_FREQ*NOVERL*COIL_CURRENT*RP*COS(2*PI*RF_FREQ*tID*DT)
            E(2) = E(2) -part_adv(JP)%Z/RP * EMAG
            E(3) = E(3) +part_adv(JP)%Y/RP * EMAG

            FIELD_POWER = FIELD_POWER + FNUM*SPWT * PARTICLE_CHARGE * &
            (-part_adv(JP)%Z/RP * EMAG * part_adv(JP)%VY &
            + part_adv(JP)%Y/RP * EMAG * part_adv(JP)%VZ)

            B(1) = B(1) + MU0*NOVERL*COIL_CURRENT * SIN(2*PI*RF_FREQ*tID*DT)
         END IF
         
      END IF

   END SUBROUTINE APPLY_RF_EB_FIELD

   SUBROUTINE APPLY_B_DIPOLE_FIELD(JP, B)

      IMPLICIT NONE

      REAL(KIND=8), DIMENSION(3), INTENT(OUT) :: B
      INTEGER, INTENT(IN) :: JP

      REAL(KIND=8), DIMENSION(3) :: PART_POSITION, RELATIVE_POSITION

      PART_POSITION = [particles(JP)%X,particles(JP)%Y,particles(JP)%Z]
      RELATIVE_POSITION = PART_POSITION - DIPOLE_POSITION

      B = MU0/4/PI*(MAGNETIC_MOMENT*RELATIVE_POSITION*DOT(RELATIVE_POSITION, DIPOLE_ORIENTATION)/MAG(RELATIVE_POSITION)**5 &
         - MAGNETIC_MOMENT*DIPOLE_ORIENTATION/MAG(RELATIVE_POSITION)**3)

   END SUBROUTINE APPLY_B_DIPOLE_FIELD

   SUBROUTINE WALL_REACT(part_adv, IP, REMOVE)
      
      IMPLICIT NONE

      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: part_adv
      INTEGER, INTENT(IN) :: IP
      LOGICAL, INTENT(OUT) :: REMOVE
      INTEGER :: JS, JR, JP
      REAL(KIND=8) :: PROB_SCALE, VEL_SCALE

      JS = part_adv(IP)%S_ID
      PROB_SCALE = 1.
      REMOVE = .FALSE.
      DO JR = 1, N_WALL_REACTIONS
         IF (WALL_REACTIONS(JR)%R_SP_ID == JS) THEN
            IF ( rf() .LE. WALL_REACTIONS(JR)%PROB/PROB_SCALE ) THEN
               
               IF (WALL_REACTIONS(JR)%N_PROD == 0) THEN
                  REMOVE = .TRUE.
                  part_adv(IP)%DTRIM = 0.
               ELSE IF (WALL_REACTIONS(JR)%N_PROD == 1) THEN
                  JP = WALL_REACTIONS(JR)%P1_SP_ID
                  part_adv(IP)%S_ID = JP
                  VEL_SCALE = SQRT(SPECIES(JS)%MOLECULAR_MASS/SPECIES(JP)%MOLECULAR_MASS)
                  part_adv(IP)%VX = part_adv(IP)%VX*VEL_SCALE
                  part_adv(IP)%VY = part_adv(IP)%VY*VEL_SCALE
                  part_adv(IP)%VZ = part_adv(IP)%VZ*VEL_SCALE

                  IF (rf() > SPECIES(JS)%SPWT/SPECIES(JP)%SPWT) THEN
                     REMOVE = .TRUE.
                     part_adv(IP)%DTRIM = 0.
                  END IF
               ELSE
                  CALL ERROR_ABORT('Number of products in wall reaction not supported.')
               END IF
               RETURN
            ELSE
               PROB_SCALE = PROB_SCALE - WALL_REACTIONS(JR)%PROB
            END IF

         END IF
      END DO


   END SUBROUTINE WALL_REACT


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!! SOLVE_POISSON_FLUID Solve Poisson's equation !!!!!!
   !!!!  with FLUID ELECTRONS as NON-LINEAR TERM     !!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   SUBROUTINE SETUP_POISSON_FLUID

      IMPLICIT NONE

      PetscInt :: d_nnz, o_nnz

      ! Create SNES environment
      CALL SNESCreate(PETSC_COMM_WORLD,snes,ierr)

      ! Create rvec (for FormFunctionFluid) and solvec (for the solution)
      CALL VecCreate(PETSC_COMM_WORLD,rvec,ierr)
      CALL VecSetSizes(rvec,PETSC_DECIDE,NNODES,ierr)
      CALL VecSetFromOptions(rvec, ierr)
      CALL VecDuplicate(rvec, solvec, ierr)

      ! Function evaluation routine
      CALL SNESSetFunction(snes,rvec,FormFunctionFluid,0,ierr)

      ! Initialize Jacobian Matrix
      CALL MatCreate(PETSC_COMM_WORLD,Jmat,ierr)
      CALL MatSetSizes(Jmat,PETSC_DECIDE,PETSC_DECIDE,NNODES,NNODES,ierr)
      CALL MatSetType(Jmat, MATMPIAIJ, ierr)

      ! Determine the number of non-zero entries per row
      IF (DIMS == 1) THEN
         d_nnz = 4
         o_nnz = 2
      ELSE IF (DIMS == 2) THEN
         d_nnz = 10
         o_nnz = 6
      ELSE IF (DIMS == 3) THEN
         d_nnz = 20  
         o_nnz = 15
      END IF

      CALL MatMPIAIJSetPreallocation(Jmat,d_nnz,PETSC_NULL_INTEGER_ARRAY,&
                                    o_nnz,PETSC_NULL_INTEGER_ARRAY,ierr)
      CALL MatSetOption(Jmat,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE,ierr)
      CALL MatSetFromOptions(Jmat,ierr)
      CALL MatSetUp(Jmat,ierr)

      CALL SNESSetJacobian(snes,Jmat,Jmat,FormJacobianFluid,0,ierr)
      CALL SNESSetFromOptions(snes,ierr)

      CALL VecScatterCreateToAll(solvec,ctx,solvec_seq,ierr)

   END SUBROUTINE SETUP_POISSON_FLUID


   SUBROUTINE SOLVE_POISSON_FLUID

      IMPLICIT NONE

      PetscScalar, POINTER :: solvec_l(:)

      ! Initialize solution vector
      IF (.NOT. ALLOCATED(PHI_FIELD)) THEN
         ALLOCATE(PHI_FIELD(NNODES))
         PHI_FIELD = 0.d0
         CALL VecSet(solvec,0.d0,ierr)
      ELSE
         CALL VecGetOwnershipRange(solvec,Istart,Iend,ierr)
         CALL VecGetArray(solvec,solvec_l,ierr)
         solvec_l = PHI_FIELD(Istart+1:Iend)
         CALL VecRestoreArray(solvec,solvec_l,ierr)
      END IF

      ! ------ SOLVE ------
      CALL SNESSolve(snes,PETSC_NULL_VEC,solvec,ierr)
      CALL SNESGetConvergedReason(snes,snesreason,ierr)
      IF (MOD(tID, STATS_EVERY) .EQ. 0 .AND. PROC_ID == 0) &
         WRITE(*,*) 'SNESConvergedReason = ', snesreason

      ! Gather solution
      CALL VecScatterBegin(ctx,solvec,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,solvec,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)

      CALL VecGetArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHI_FIELD)) DEALLOCATE(PHI_FIELD)
      ALLOCATE(PHI_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)

      IF (BOOL_CONDUCTIVE_BC) CALL ASSIGN_CONDUCTIVE_PHI
      CALL GET_FLUID_DENSITY

   END SUBROUTINE SOLVE_POISSON_FLUID


   SUBROUTINE CLEANUP_POISSON_FLUID

      IMPLICIT NONE

      CALL VecScatterDestroy(ctx, ierr)
      CALL VecDestroy(solvec_seq,ierr)
      CALL VecDestroy(solvec, ierr)
      CALL VecDestroy(rvec, ierr)
      CALL SNESDestroy(snes, ierr)
      CALL MatDestroy(Jmat,ierr)

   END SUBROUTINE CLEANUP_POISSON_FLUID


   SUBROUTINE FormFunctionFluid(snes,x,f,dummy,ierr_l)

      IMPLICIT NONE

      SNES snes
      Vec x,f
      PetscErrorCode ierr_l
      INTEGER dummy(*)
      PetscScalar, POINTER :: RESIDUAL(:)
      CHARACTER(LEN=512)  :: filename

      INTEGER :: I, IC, IFLUID, P, Q, VP, VQ
      INTEGER :: V1, V2, V3, V4, VMN, FACE_PG
      REAL(KIND=8) :: Y1, Y2, Y3
      REAL(KIND=8) :: EPS_REL, KPQ, VALUETOADD, LENGTH, AREA, VOLUME
      REAL(KIND=8) :: KQ, N0, T0, PHI0, KAPPA

      IF (MOD(tID, STATS_EVERY) .EQ. 0) CALL ONLYMASTERPRINT1(PROC_ID, 'FormFunctionFluid Called')
      
      CALL VecScatterBegin(ctx,x,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,x,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
   
      
      CALL VecGetArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHI_FIELD_NEW)) DEALLOCATE(PHI_FIELD_NEW)
      ALLOCATE(PHI_FIELD_NEW, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)

      ALLOCATE(RHS_NEW, SOURCE = RHS)
      RHS_NEW = 0.d0

      CALL VecGetOwnershipRange( f, Istart, Iend, ierr)

      IF (DIMS == 1) THEN
         DO IC = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(IC)

            IF (U1D_GRID%CELL_PG(IC) == -1) THEN
               EPS_REL = 1.d0
            ELSE
               EPS_REL = GRID_BC(U1D_GRID%CELL_PG(IC))%EPS_REL
            END IF
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 2
               VP = U1D_GRID%CELL_NODES(P,IC) - 1
               IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
               IF (VP >= Istart .AND. VP < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP)) THEN
                     DO Q = 1, 2
                        VQ = U1D_GRID%CELL_NODES(Q,IC) - 1
                        IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                        KPQ = LENGTH*(U1D_GRID%BASIS_COEFFS(1,P,IC)*U1D_GRID%BASIS_COEFFS(1,Q,IC))*EPS_REL

                        IF (IS_CONDUCTIVE(VQ)) PHI_FIELD_NEW(VQ+1) = PHI_FIELD_NEW(VQ+1) + CONDUCTOR_BIASMAP(VQ)
                        RHS_NEW(VP) = RHS_NEW(VP) + KPQ*PHI_FIELD_NEW(VQ+1)

                        !!! FLUID ELECTRONS !!!

                        VALUETOADD = 0
                        DO IFLUID = 1, N_ELECTRON_FLUIDS
                           N0 = ELECTRON_FLUIDS(IFLUID)%N0
                           T0 = ELECTRON_FLUIDS(IFLUID)%T0
                           PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0
                           
                           IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                              KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                              VALUETOADD = VALUETOADD + &
                              QE*N0/(EPS0*EPS_SCALING**2)*LENGTH &
                              *(1-QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA+1./2.)

                           ELSE
                              VALUETOADD = VALUETOADD + &
                              QE*N0/(EPS0*EPS_SCALING**2)*LENGTH &
                              *EXP(QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0))
                           END IF
                        END DO

                        IF (P == Q) THEN
                           VALUETOADD = VALUETOADD/3.
                        ELSE
                           VALUETOADD = VALUETOADD/6.
                        END IF
                        IF (GRID_BC(U1D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                           RHS_NEW(VP) = RHS_NEW(VP) + VALUETOADD
                        END IF
                     END DO
                  END IF
               END IF
            END DO
         END DO
      ELSE IF (DIMS == 2) THEN
         DO IC = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(IC)

            IF (U2D_GRID%CELL_PG(IC) == -1) THEN
               EPS_REL = 1.d0
            ELSE
               EPS_REL = GRID_BC(U2D_GRID%CELL_PG(IC))%EPS_REL
            END IF
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,IC) - 1
               IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
               IF (VP >= Istart .AND. VP < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP)) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,IC) - 1
                        IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,IC)*U2D_GRID%BASIS_COEFFS(1,Q,IC) &
                                    + U2D_GRID%BASIS_COEFFS(2,P,IC)*U2D_GRID%BASIS_COEFFS(2,Q,IC))*EPS_REL

                        IF (AXI) THEN
                           V1 = U2D_GRID%CELL_NODES(1,IC)
                           V2 = U2D_GRID%CELL_NODES(2,IC)
                           V3 = U2D_GRID%CELL_NODES(3,IC)
                           Y1 = U2D_GRID%NODE_COORDS(2, V1)
                           Y2 = U2D_GRID%NODE_COORDS(2, V2)
                           Y3 = U2D_GRID%NODE_COORDS(2, V3)

                           KPQ = KPQ*(Y1+Y2+Y3)/3.
                        END IF

                        IF (IS_CONDUCTIVE(VQ)) PHI_FIELD_NEW(VQ+1) = PHI_FIELD_NEW(VQ+1) + CONDUCTOR_BIASMAP(VQ)
                        RHS_NEW(VP) = RHS_NEW(VP) + KPQ*PHI_FIELD_NEW(VQ+1)

                        !!! FLUID ELECTRONS !!!

                        VALUETOADD = 0
                        DO IFLUID = 1, N_ELECTRON_FLUIDS
                           N0 = ELECTRON_FLUIDS(IFLUID)%N0
                           T0 = ELECTRON_FLUIDS(IFLUID)%T0
                           PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0
                           
                           IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                              KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                              VALUETOADD = VALUETOADD + &
                              QE*N0/(EPS0*EPS_SCALING**2)*AREA &
                              *(1-QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA+1./2.)

                           ELSE
                              VALUETOADD = VALUETOADD + &
                              QE*N0/(EPS0*EPS_SCALING**2)*AREA &
                              *EXP(QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0))
                           END IF
                        END DO

                        IF (P == Q) THEN
                           VALUETOADD = VALUETOADD/6.
                           IF (AXI) THEN
                              ! We do cyclic permutation using MOD 
                              V1 = U2D_GRID%CELL_NODES(1 + MOD(P-1,3),IC) ! Start from P node in cell I
                              V2 = U2D_GRID%CELL_NODES(1 + MOD(P,3),IC)
                              V3 = U2D_GRID%CELL_NODES(1 + MOD(P+1,3),IC)
                              Y1 = U2D_GRID%NODE_COORDS(2, V1)
                              Y2 = U2D_GRID%NODE_COORDS(2, V2)
                              Y3 = U2D_GRID%NODE_COORDS(2, V3)

                              VALUETOADD = VALUETOADD*(3*Y1+Y2+Y3)/5.
                           END IF
                        ELSE
                           VALUETOADD = VALUETOADD/12.
                           IF (AXI) THEN
                              ! We have to choose first P and Q node, then choose the last one using MOD
                              V1 = VP + 1
                              V2 = VQ + 1
                              V3 = U2D_GRID%CELL_NODES(1 + MOD(Q,3),IC)
                              IF (V3 == V1 .OR. V3 == V2) V3 = U2D_GRID%CELL_NODES(1 + MOD(Q+1,3),IC)
                              Y1 = U2D_GRID%NODE_COORDS(2, V1)
                              Y2 = U2D_GRID%NODE_COORDS(2, V2)
                              Y3 = U2D_GRID%NODE_COORDS(2, V3)

                              VALUETOADD = VALUETOADD*(2*Y1+2*Y2+Y3)/5.
                           END IF
                        END IF

                        IF (GRID_BC(U2D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                           RHS_NEW(VP) = RHS_NEW(VP) + VALUETOADD
                        END IF
                     END DO
                  END IF
               END IF
            END DO
         END DO
      ELSE IF (DIMS == 3) THEN
         DO IC = 1, NCELLS
            VOLUME = U3D_GRID%CELL_VOLUMES(IC)

            IF (U3D_GRID%CELL_PG(IC) == -1) THEN
               EPS_REL = 1.d0
            ELSE
               EPS_REL = GRID_BC(U3D_GRID%CELL_PG(IC))%EPS_REL
            END IF
            
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,IC) - 1
               IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
               IF (VP >= Istart .AND. VP < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP)) THEN
                     DO Q = 1, 4
                        VQ = U3D_GRID%CELL_NODES(Q,IC) - 1
                        IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                        KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,IC)*U3D_GRID%BASIS_COEFFS(1,Q,IC) &
                                    + U3D_GRID%BASIS_COEFFS(2,P,IC)*U3D_GRID%BASIS_COEFFS(2,Q,IC) &
                                    + U3D_GRID%BASIS_COEFFS(3,P,IC)*U3D_GRID%BASIS_COEFFS(3,Q,IC))*EPS_REL

                        IF (IS_CONDUCTIVE(VQ)) PHI_FIELD_NEW(VQ+1) = PHI_FIELD_NEW(VQ+1) + CONDUCTOR_BIASMAP(VQ)
                        RHS_NEW(VP) = RHS_NEW(VP) + KPQ*PHI_FIELD_NEW(VQ+1)

                        !!!! FLUID ELECTRONS !!!

                        VALUETOADD = 0
                        DO IFLUID = 1, N_ELECTRON_FLUIDS
                           N0 = ELECTRON_FLUIDS(IFLUID)%N0
                           T0 = ELECTRON_FLUIDS(IFLUID)%T0
                           PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0
                           
                           IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                              KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                              VALUETOADD = VALUETOADD + &
                              QE*N0/(EPS0*EPS_SCALING**2)*VOLUME &
                              *(1-QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA+1./2.)

                           ELSE
                              VALUETOADD = VALUETOADD + &
                              QE*N0/(EPS0*EPS_SCALING**2)*VOLUME &
                              *EXP(QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0))
                           END IF
                        END DO

                        IF (P == Q) THEN
                           VALUETOADD = VALUETOADD/10.
                        ELSE
                           VALUETOADD = VALUETOADD/20.
                        END IF

                        IF (GRID_BC(U3D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                           RHS_NEW(VP) = RHS_NEW(VP) + VALUETOADD
                        END IF
                     END DO
                  END IF
               END IF
            END DO
         END DO 
      END IF

      DO I = 0, NNODES-1
         IF (IS_DIRICHLET(I)) THEN
            ! RHS_NEW(I-1) = DIRICHLET(I-1)
            RHS_NEW(I) = PHI_FIELD_NEW(I+1)
         ELSE IF (IS_CONDUCTIVE(I) .AND. CONDUCTOR_NODEMAP(I) /= I) THEN
            RHS_NEW(I) = PHI_FIELD_NEW(I+1)
         ELSE IF (IS_NEUMANN(I)) THEN
            RHS_NEW(I) = RHS_NEW(I) + NEUMANN(I)
         END IF
      END DO

      ! Compute the residual
      CALL VecGetOwnershipRange(f,Istart,Iend,ierr)
      CALL VecGetArray(f,RESIDUAL,ierr_l)
      RESIDUAL = RHS_NEW(Istart:Iend-1) - RHS(Istart:Iend-1)
      CALL VecRestoreArray(f,RESIDUAL,ierr_l)


      CALL VecNorm(f,NORM_2,norm,ierr)

      IF (PROC_ID == 0) THEN
         IF (MOD(tID, STATS_EVERY) .EQ. 0) WRITE(*,*) '||RESIDUAL|| = ', norm
         WRITE(filename, "(A,A)") TRIM(ADJUSTL(RESIDUAL_SAVE_PATH)), "residuals" ! Compose filename   
         OPEN(66331, FILE=filename, POSITION='append', STATUS='unknown', ACTION='write')
         WRITE(66331,*) tID, norm
         CLOSE(66331)
      END IF

      DEALLOCATE(RHS_NEW)

   END SUBROUTINE FormFunctionFluid

   SUBROUTINE FormJacobianFluid(snes,x,jac,prec,dummy,ierr_l)
   
      IMPLICIT NONE

      SNES snes
      Vec x
      Mat  jac, prec
      PetscErrorCode ierr_l
      PetscBool      flg
      PetscScalar    mat_value
      INTEGER dummy(*)

      INTEGER :: I, IC, IFLUID, P, Q, VP, VQ
      INTEGER :: V1, V2, V3, V4, VMN, FACE_PG
      REAL(KIND=8) :: Y1, Y2, Y3
      REAL(KIND=8) :: EPS_REL, KPQ, VALUETOADD, FACTOR, LENGTH, AREA, VOLUME
      REAL(KIND=8) :: KQ, N0, T0, PHI0, KAPPA


      IF (MOD(tID, STATS_EVERY) .EQ. 0) CALL ONLYMASTERPRINT1(PROC_ID, 'FormJacobianFluid Called')



      CALL MatZeroEntries(jac,ierr)
      ! CALL MatAssemblyBegin(jac, MAT_FLUSH_ASSEMBLY, ierr)
      ! CALL MatAssemblyEnd(jac, MAT_FLUSH_ASSEMBLY, ierr)

      CALL VecScatterBegin(ctx,x,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,x,solvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)

      CALL VecGetArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHI_FIELD_NEW)) DEALLOCATE(PHI_FIELD_NEW)
      ALLOCATE(PHI_FIELD_NEW, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(solvec_seq,PHI_FIELD_TEMP,ierr)


      CALL MatGetOwnershipRange( jac, Istart, Iend, ierr)

      ! Accumulate Jacobian. All this is in principle not needed since we already have Amat.

      IF (DIMS == 1) THEN
         DO IC = 1, NCELLS
            LENGTH = U1D_GRID%SEGMENT_LENGTHS(IC)

            IF (U1D_GRID%CELL_PG(IC) == -1) THEN
               EPS_REL = 1.d0
            ELSE
               EPS_REL = GRID_BC(U1D_GRID%CELL_PG(IC))%EPS_REL
            END IF
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 2
               VP = U1D_GRID%CELL_NODES(P,IC) - 1
               IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
               IF (VP >= Istart .AND. VP < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP)) THEN
                     DO Q = 1, 2
                        VQ = U1D_GRID%CELL_NODES(Q,IC) - 1
                        IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                        KPQ = LENGTH*(U1D_GRID%BASIS_COEFFS(1,P,IC)*U1D_GRID%BASIS_COEFFS(1,Q,IC))*EPS_REL
                        CALL MatSetValue(jac,VP,VQ,KPQ,ADD_VALUES,ierr)

                        !!! FLUID ELECTRONS !!!
                        IF (IS_CONDUCTIVE(VQ)) PHI_FIELD_NEW(VQ+1) = PHI_FIELD_NEW(VQ+1) + CONDUCTOR_BIASMAP(VQ)

                        
                        VALUETOADD = 0
                        DO IFLUID = 1, N_ELECTRON_FLUIDS

                           N0 = ELECTRON_FLUIDS(IFLUID)%N0
                           T0 = ELECTRON_FLUIDS(IFLUID)%T0
                           PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0
                           KQ = QE*QE*N0/(EPS0*EPS_SCALING**2*KB*T0)*LENGTH
                           
                           IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                              KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                              VALUETOADD = VALUETOADD + &
                              KQ *(2.*KAPPA-1.)/(2.*KAPPA-3.) &
                              *(1-QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA-1./2.)

                           ELSE
                              VALUETOADD = VALUETOADD + &
                              KQ * EXP(QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0))
                           END IF
                        END DO

                        IF (P == Q) THEN
                           VALUETOADD = VALUETOADD/3.
                        ELSE
                           VALUETOADD = VALUETOADD/6.
                        END IF
                        IF (GRID_BC(U1D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                           CALL MatSetValue(jac,VP,VQ,VALUETOADD,ADD_VALUES,ierr)
                        END IF
                     END DO
                  END IF
               END IF
            END DO
         END DO
      ELSE IF (DIMS == 2) THEN
         DO IC = 1, NCELLS
            AREA = U2D_GRID%CELL_AREAS(IC)

            IF (U2D_GRID%CELL_PG(IC) == -1) THEN
               EPS_REL = 1.d0
            ELSE
               EPS_REL = GRID_BC(U2D_GRID%CELL_PG(IC))%EPS_REL
            END IF
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 3
               VP = U2D_GRID%CELL_NODES(P,IC) - 1
               IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
               IF (VP >= Istart .AND. VP < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP)) THEN
                     DO Q = 1, 3
                        VQ = U2D_GRID%CELL_NODES(Q,IC) - 1
                        IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                        KPQ = AREA*(U2D_GRID%BASIS_COEFFS(1,P,IC)*U2D_GRID%BASIS_COEFFS(1,Q,IC) &
                                    + U2D_GRID%BASIS_COEFFS(2,P,IC)*U2D_GRID%BASIS_COEFFS(2,Q,IC))*EPS_REL

                        IF (AXI) THEN
                           V1 = U2D_GRID%CELL_NODES(1,IC)
                           V2 = U2D_GRID%CELL_NODES(2,IC)
                           V3 = U2D_GRID%CELL_NODES(3,IC)
                           Y1 = U2D_GRID%NODE_COORDS(2, V1)
                           Y2 = U2D_GRID%NODE_COORDS(2, V2)
                           Y3 = U2D_GRID%NODE_COORDS(2, V3)

                           KPQ = KPQ*(Y1+Y2+Y3)/3.
                        END IF
                        CALL MatSetValue(jac,VP,VQ,KPQ,ADD_VALUES,ierr)

                        !!! FLUID ELECTRONS !!!

                        IF (IS_CONDUCTIVE(VQ)) PHI_FIELD_NEW(VQ+1) = PHI_FIELD_NEW(VQ+1) + CONDUCTOR_BIASMAP(VQ)

                        VALUETOADD = 0
                        DO IFLUID = 1, N_ELECTRON_FLUIDS
                           
                           N0 = ELECTRON_FLUIDS(IFLUID)%N0
                           T0 = ELECTRON_FLUIDS(IFLUID)%T0
                           PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0
                           KQ = QE*QE*N0/(EPS0*EPS_SCALING**2*KB*T0)*AREA
                           
                           IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                              KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                              VALUETOADD = VALUETOADD + &
                              KQ * (2.*KAPPA-1.)/(2.*KAPPA-3.) &
                              *(1-QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA-1./2.)

                           ELSE
                              VALUETOADD = VALUETOADD + &
                              KQ * EXP(QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0))
                           END IF
                        END DO

                        IF (P == Q) THEN
                           VALUETOADD = VALUETOADD/6.
                           IF (AXI) THEN
                              ! We do cyclic permutation using MOD 
                              V1 = U2D_GRID%CELL_NODES(1 + MOD(P-1,3),IC) ! Start from P node in cell I
                              V2 = U2D_GRID%CELL_NODES(1 + MOD(P,3),IC)
                              V3 = U2D_GRID%CELL_NODES(1 + MOD(P+1,3),IC)

                              Y1 = U2D_GRID%NODE_COORDS(2, V1)
                              Y2 = U2D_GRID%NODE_COORDS(2, V2)
                              Y3 = U2D_GRID%NODE_COORDS(2, V3)

                              VALUETOADD = VALUETOADD*(3*Y1+Y2+Y3)/5.
                           END IF
                        ELSE
                           VALUETOADD = VALUETOADD/12.
                           IF (AXI) THEN
                              ! We have to choose first P and Q node, then choose the last one using MOD
                              V1 = VP + 1
                              V2 = VQ + 1
                              V3 = U2D_GRID%CELL_NODES(1 + MOD(Q,3),IC)
                              IF (V3 == V1 .OR. V3 == V2) V3 = U2D_GRID%CELL_NODES(1 + MOD(Q+1,3),IC)
                              Y1 = U2D_GRID%NODE_COORDS(2, V1)
                              Y2 = U2D_GRID%NODE_COORDS(2, V2)
                              Y3 = U2D_GRID%NODE_COORDS(2, V3)

                              VALUETOADD = VALUETOADD*(2*Y1+2*Y2+Y3)/5.
                           END IF
                        END IF
                        IF (GRID_BC(U2D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                           CALL MatSetValue(jac,VP,VQ,VALUETOADD,ADD_VALUES,ierr)
                        END IF
                     END DO
                  END IF
               END IF
            END DO
         END DO
      ELSE IF (DIMS == 3) THEN
         DO IC = 1, NCELLS

            VOLUME = U3D_GRID%CELL_VOLUMES(IC)

            IF (U3D_GRID%CELL_PG(IC) == -1) THEN
               EPS_REL = 1.d0
            ELSE
               EPS_REL = GRID_BC(U3D_GRID%CELL_PG(IC))%EPS_REL
            END IF
            
            ! We need to ADD to a sparse matrix entry.
            DO P = 1, 4
               VP = U3D_GRID%CELL_NODES(P,IC) - 1
               IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
               IF (VP >= Istart .AND. VP < Iend) THEN
                  IF (.NOT. IS_DIRICHLET(VP)) THEN
                     DO Q = 1, 4
                        VQ = U3D_GRID%CELL_NODES(Q,IC) - 1
                        IF (IS_CONDUCTIVE(VQ)) VQ = CONDUCTOR_NODEMAP(VQ)
                        KPQ = VOLUME*(U3D_GRID%BASIS_COEFFS(1,P,IC)*U3D_GRID%BASIS_COEFFS(1,Q,IC) &
                                    + U3D_GRID%BASIS_COEFFS(2,P,IC)*U3D_GRID%BASIS_COEFFS(2,Q,IC) &
                                    + U3D_GRID%BASIS_COEFFS(3,P,IC)*U3D_GRID%BASIS_COEFFS(3,Q,IC))*EPS_REL
                        CALL MatSetValue(jac,VP,VQ,KPQ,ADD_VALUES,ierr)
                        
                        
                        !!! FLUID ELECTRONS !!!

                        IF (IS_CONDUCTIVE(VQ)) PHI_FIELD_NEW(VQ+1) = PHI_FIELD_NEW(VQ+1) + CONDUCTOR_BIASMAP(VQ)

                        VALUETOADD = 0
                        DO IFLUID = 1, N_ELECTRON_FLUIDS

                           N0 = ELECTRON_FLUIDS(IFLUID)%N0
                           T0 = ELECTRON_FLUIDS(IFLUID)%T0
                           PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0
                           KQ = QE*QE*N0/(EPS0*EPS_SCALING**2*KB*T0)*VOLUME
                           
                           IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                              KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                              VALUETOADD = VALUETOADD + &
                              KQ * (2.*KAPPA-1.)/(2.*KAPPA-3.) &
                              *(1-QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA-1./2.)

                           ELSE
                              VALUETOADD = VALUETOADD + &
                              KQ * EXP(QE*(PHI_FIELD_NEW(VQ+1)-PHI0)/(KB*T0))
                           END IF
                        END DO

                        IF (P == Q) THEN
                           VALUETOADD = VALUETOADD/10.
                        ELSE
                           VALUETOADD = VALUETOADD/20.
                        END IF
                        IF (GRID_BC(U3D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                           CALL MatSetValue(jac,VP,VQ,VALUETOADD,ADD_VALUES,ierr)
                        END IF
                     END DO
                  END IF

               END IF
            END DO
         END DO
      END IF

      CALL MatAssemblyBegin(jac, MAT_FLUSH_ASSEMBLY, ierr)
      CALL MatAssemblyEnd(jac, MAT_FLUSH_ASSEMBLY, ierr)

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) THEN
            CALL MatSetValue(jac,I,I,1.d0,INSERT_VALUES,ierr)
         ELSE IF (IS_CONDUCTIVE(I) .AND. CONDUCTOR_NODEMAP(I) /= I) THEN
            CALL MatSetValue(jac,I,I,1.d0,INSERT_VALUES,ierr)
         END IF
      END DO

      CALL MatAssemblyBegin(jac,MAT_FINAL_ASSEMBLY,ierr)
      CALL MatAssemblyEnd(jac,MAT_FINAL_ASSEMBLY,ierr)

      flg  = PETSC_FALSE
      CALL PetscOptionsHasName(PETSC_NULL_OPTIONS,PETSC_NULL_CHARACTER,"-snes_mf_operator",flg,ierr)
      IF (flg) THEN  ! We want only the preconditioner to be filled. The Jacobian is computed from finite differencing.
         CALL MatSetFromOptions(prec,ierr)
         CALL MatSetUp(prec,ierr)
         CALL MatAssemblyBegin(prec,MAT_FINAL_ASSEMBLY,ierr)
         CALL MatAssemblyEnd(prec,MAT_FINAL_ASSEMBLY,ierr)
      END IF


   END SUBROUTINE FormJacobianFluid


   SUBROUTINE FLUID_ELECTRONS_SURFACE_CHARGING

      IMPLICIT NONE

      INTEGER :: IC, IP, FACE_PG, IG, IFLUID
      INTEGER :: V1, V2, V3, VV1, VV2, VV3, VMN
      REAL(KIND=8) :: Y1, Y2, AREA, CHARGE, FACTOR
      REAL(KIND=8) :: FLUX1, FLUX2, FLUX3
      REAL(KIND=8) :: N0, T0, PHI0, KAPPA
      REAL(KIND=8) :: E0, V0, B0, AK, DOT_PRODUCT
      REAL(KIND=8), DIMENSION(3) :: FACE_NORMAL
      REAL(KIND=8) :: N1, E1, N2, E2

      IF (DIMS == 1) THEN
         DO IC = 1, NCELLS
            IF (CELL_PROCS(IC) == PROC_ID) THEN
               DO IP = 1, 2
                  FACE_PG = U1D_GRID%CELL_EDGES_PG(IP, IC)
                  IF (FACE_PG == -1) CYCLE
                  IF ( (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC & 
                     .OR. GRID_BC(FACE_PG)%FIELD_BC == CONDUCTIVE_BC &
                     .OR. GRID_BC(FACE_PG)%FIELD_BC == SPICE_NODE_BC) & 
                     .AND. GRID_BC(U1D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN

                     V1 = U1D_GRID%CELL_NODES(IP,IC)
                     AREA = 1. ! Flux should be on unit surface

                     FLUX1 = 0
                     DO IFLUID = 1, N_ELECTRON_FLUIDS
                        N0 = ELECTRON_FLUIDS(IFLUID)%N0
                        T0 = ELECTRON_FLUIDS(IFLUID)%T0
                        PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0

                        CHARGE = -QE*N0/(EPS0*EPS_SCALING**2)*SQRT(KB*T0/(2*PI*ME))*AREA*DT
                        
                        IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                           KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                           FACTOR = SQRT(KAPPA-3./2.)*GAMMA(KAPPA-1.)/GAMMA(KAPPA-1./2.)

                           FLUX1 = FLUX1 + & 
                                 CHARGE*FACTOR*(1-QE*(PHI_FIELD(V1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA+1.)
                        ELSE
                           FLUX1 = FLUX1 + CHARGE*EXP(QE*(PHI_FIELD(V1)-PHI0)/(KB*T0))
                        END IF
                     END DO

                     IF (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC) THEN
                        SURFACE_CHARGE(V1) = SURFACE_CHARGE(V1) + FLUX1

                     ELSE IF (GRID_BC(FACE_PG)%FIELD_BC == CONDUCTIVE_BC) THEN
                        IG = GRID_BC(FACE_PG)%CONDUCTIVE_PART_ID
                        VMN = CONNECTED_COND_SURFACES(IG)%MASTER_NODE
                        SURFACE_CHARGE(VMN) = SURFACE_CHARGE(VMN) + FLUX1
                     
                     ELSE IF (GRID_BC(FACE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                        AREA = (YMAX-YMIN)*(ZMAX-ZMIN)
                        FLUX1 = FLUX1/DT*(EPS0*EPS_SCALING**2)*AREA
                        GRID_BC(FACE_PG)%SPICE_NODE_CURRENT = GRID_BC(FACE_PG)%SPICE_NODE_CURRENT + FLUX1
                     END IF
                  END IF
               END DO
            END IF
         END DO

      ELSE IF (DIMS == 2) THEN
         DO IC = 1, NCELLS
            IF (CELL_PROCS(IC) == PROC_ID) THEN
               DO IP = 1, 3
                  FACE_PG = U2D_GRID%CELL_EDGES_PG(IP, IC)
                  IF (FACE_PG == -1) CYCLE

                  IF ( (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC &
                     .OR.GRID_BC(FACE_PG)%FIELD_BC == CONDUCTIVE_BC &
                     .OR. GRID_BC(FACE_PG)%FIELD_BC == SPICE_NODE_BC) &
                     .AND. GRID_BC(U2D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN

                     ! VV1 = 1 + MOD(IP-1,3)
                     ! VV2 = 1 + MOD(IP,3)
                     IF (IP == 1) THEN
                        VV1 = 1
                        VV2 = 2
                     ELSE IF (IP == 2) THEN
                        VV1 = 2
                        VV2 = 3
                     ELSE IF (IP == 3) THEN
                        VV1 = 3
                        VV2 = 1
                     END IF
                     V1 = U2D_GRID%CELL_NODES(VV1,IC)
                     V2 = U2D_GRID%CELL_NODES(VV2,IC)
                     Y1 = U2D_GRID%NODE_COORDS(2, V1)
                     Y2 = U2D_GRID%NODE_COORDS(2, V2)
                     AREA = U2D_GRID%CELL_EDGES_LEN(IP,IC)

                     FLUX1 = 0.
                     FLUX2 = 0.
                     DO IFLUID = 1, N_ELECTRON_FLUIDS
                        N0 = ELECTRON_FLUIDS(IFLUID)%N0
                        T0 = ELECTRON_FLUIDS(IFLUID)%T0
                        PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0

                        CHARGE = -QE*N0/(EPS0*EPS_SCALING**2)*SQRT(KB*T0/(2*PI*ME))*AREA*DT
                        
                        IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                           KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                           FACTOR = SQRT(KAPPA-3./2.)*GAMMA(KAPPA-1.)/GAMMA(KAPPA-1./2.)

                           FLUX1 = FLUX1 + CHARGE*FACTOR*(1-QE*(PHI_FIELD(V1)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA+1.)
                           FLUX2 = FLUX2 + CHARGE*FACTOR*(1-QE*(PHI_FIELD(V2)-PHI0)/(KB*T0*(KAPPA-3./2.)))**(-KAPPA+1.)
                        ELSE
                           FLUX1 = FLUX1 + CHARGE*EXP(QE*(PHI_FIELD(V1)-PHI0)/(KB*T0))
                           FLUX2 = FLUX2 + CHARGE*EXP(QE*(PHI_FIELD(V2)-PHI0)/(KB*T0))
                        END IF
                     END DO

                     IF (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC) THEN
                        IF (AXI) THEN
                           SURFACE_CHARGE(V1) = SURFACE_CHARGE(V1) +&
                           (FLUX1*(3.*Y1+Y2) + FLUX2*(Y1+Y2))/12.
                           SURFACE_CHARGE(V2) = SURFACE_CHARGE(V2) +&
                           (FLUX1*(Y1+Y2) + FLUX2*(Y1+3.*Y2))/12.
                        ELSE
                           SURFACE_CHARGE(V1) = SURFACE_CHARGE(V1) + (FLUX1/3. + FLUX2/6.)
                           SURFACE_CHARGE(V2) = SURFACE_CHARGE(V2) + (FLUX1/6. + FLUX2/3.)
                        END IF

                     ELSE IF (GRID_BC(FACE_PG)%FIELD_BC == CONDUCTIVE_BC) THEN
                        IG = GRID_BC(FACE_PG)%CONDUCTIVE_PART_ID
                        VMN = CONNECTED_COND_SURFACES(IG)%MASTER_NODE
                        IF (AXI) THEN
                           SURFACE_CHARGE(VMN) = SURFACE_CHARGE(VMN) + (FLUX1*(4*Y1 + 2*Y2)+FLUX2*(2*Y1 + 4*Y2))/12.
                        ELSE
                           SURFACE_CHARGE(VMN) = SURFACE_CHARGE(VMN) + (FLUX1+FLUX2)/2.
                        END IF

                     ELSE IF (GRID_BC(FACE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                        AREA = (ZMAX-ZMIN)
                        FLUX1 = FLUX1/DT*(EPS0*EPS_SCALING**2)*AREA
                        FLUX2 = FLUX2/DT*(EPS0*EPS_SCALING**2)*AREA
                        IF (AXI) THEN
                           FLUX1 = FLUX1*(Y1+Y2)/2.
                           FLUX2 = FLUX2*(Y1+Y2)/2.
                        END IF
                        GRID_BC(FACE_PG)%SPICE_NODE_CURRENT = GRID_BC(FACE_PG)%SPICE_NODE_CURRENT + (FLUX1+FLUX2)/2.
                     END IF
                  END IF
               END DO
            END IF
         END DO

      ELSE IF (DIMS == 3) THEN
         DO IC = 1, NCELLS
            IF (CELL_PROCS(IC) == PROC_ID) THEN
               DO IP=1, 4
                  FACE_PG = U3D_GRID%CELL_FACES_PG(IP, IC)
                  IF (FACE_PG == -1) CYCLE

                  IF ((GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC &
                     .OR. GRID_BC(FACE_PG)%FIELD_BC == CONDUCTIVE_BC &
                     .OR. GRID_BC(FACE_PG)%FIELD_BC == SPICE_NODE_BC) &
                     .AND. GRID_BC(U3D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
                     IF (IP == 1) THEN
                        VV1 = 1
                        VV2 = 3
                        VV3 = 2
                     ELSE IF (IP == 2) THEN
                        VV1 = 1
                        VV2 = 2
                        VV3 = 4
                     ELSE IF (IP == 3) THEN
                        VV1 = 2
                        VV2 = 3
                        VV3 = 4
                     ELSE IF (IP == 4) THEN
                        VV1 = 1
                        VV2 = 4
                        VV3 = 3
                     END IF

                     V1 = U3D_GRID%CELL_NODES(VV1,IC)
                     V2 = U3D_GRID%CELL_NODES(VV2,IC)
                     V3 = U3D_GRID%CELL_NODES(VV3,IC)    
                     AREA = U3D_GRID%FACE_AREA(IP,IC)

                     FLUX1 = 0.
                     FLUX2 = 0.
                     FLUX3 = 0.
                     DO IFLUID = 1, N_ELECTRON_FLUIDS
                        N0 = ELECTRON_FLUIDS(IFLUID)%N0
                        T0 = ELECTRON_FLUIDS(IFLUID)%T0
                        PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0

                        CHARGE = -QE*N0/(EPS0*EPS_SCALING**2)*SQRT(KB*T0/(2*PI*ME))*AREA*DT
                        
                        IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                           KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                           FACTOR = SQRT(KAPPA-3./2.)*GAMMA(KAPPA-1.)/GAMMA(KAPPA-1./2.)

                           FLUX1 = FLUX1 + CHARGE*FACTOR*(1-QE*(PHI_FIELD(V1)-PHI0)/(KB*T0*(KAPPA-3./2.)))&
                           **(-KAPPA+1.)
                           FLUX2 = FLUX2 + CHARGE*FACTOR*(1-QE*(PHI_FIELD(V2)-PHI0)/(KB*T0*(KAPPA-3./2.)))&
                           **(-KAPPA+1.)
                           FLUX3 = FLUX3 + CHARGE*FACTOR*(1-QE*(PHI_FIELD(V3)-PHI0)/(KB*T0*(KAPPA-3./2.)))&
                           **(-KAPPA+1.)
                        ELSE
                           FLUX1 = FLUX1 + CHARGE*EXP(QE*(PHI_FIELD(V1)-PHI0)/(KB*T0))
                           FLUX2 = FLUX2 + CHARGE*EXP(QE*(PHI_FIELD(V2)-PHI0)/(KB*T0))
                           FLUX3 = FLUX3 + CHARGE*EXP(QE*(PHI_FIELD(V3)-PHI0)/(KB*T0))
                        END IF
                     END DO

                     !!!! AURORAL FLUXES !!!!
                     ! Implementation for anisotropic auroral flux with Kappa distribution
                     IF (BOOL_ANISOTROPIC_FLUID) THEN
                        FACE_NORMAL = U3D_GRID%FACE_NORMAL(:,IP,IC)
                        DOT_PRODUCT = DOT(FACE_NORMAL,ANISOTROPIC_FLUIDS%DIRECTION)
                        IF (DOT_PRODUCT > 0.) THEN
                           N0    = ANISOTROPIC_FLUIDS%N0
                           E0    = ANISOTROPIC_FLUIDS%E0
                           V0    = ANISOTROPIC_FLUIDS%V0
                           PHI0  = ANISOTROPIC_FLUIDS%PHI0
                           KAPPA = ANISOTROPIC_FLUIDS%KAPPA_INDEX
                           B0    = ANISOTROPIC_FLUIDS%B0

                           AK = -QE*N0/(EPS0*EPS_SCALING**2)*AREA*DT&
                              *B0*SQRT(QE*E0*(KAPPA-3./2.)/(2*PI*ME))*GAMMA(KAPPA-1.)/GAMMA(KAPPA-1./2.)

                           FLUX1 = FLUX2 + DOT_PRODUCT*AK &
                                 *(1 - (1-1/B0)*(1+(QE*(V0+PHI_FIELD(V1)-PHI0))/(QE*E0*(KAPPA-3./2.)*(B0-1)))**(-KAPPA+1.))
                           FLUX2 = FLUX2 + DOT_PRODUCT*AK &
                                 *(1 - (1-1/B0)*(1+(QE*(V0+PHI_FIELD(V2)-PHI0))/(QE*E0*(KAPPA-3./2.)*(B0-1)))**(-KAPPA+1.))
                           FLUX3 = FLUX3 + DOT_PRODUCT*AK &
                                 *(1 - (1-1/B0)*(1+(QE*(V0+PHI_FIELD(V3)-PHI0))/(QE*E0*(KAPPA-3./2.)*(B0-1)))**(-KAPPA+1.))
                           
                           N1 = CUT_BIMAXWELL_FLUIDS%N1
                           E1 = CUT_BIMAXWELL_FLUIDS%E1

                           AK = -QE*N1/(EPS0*EPS_SCALING**2)*AREA*DT*SQRT(QE*E1/(2*PI*ME))

                           FLUX1 = FLUX1 + AK &
                                 *(1 - EXP(-(QE*(V0+PHI_FIELD(V1)-PHI0))/(QE*E1)))
                           FLUX2 = FLUX2 + AK &
                                 *(1 - EXP(-(QE*(V0+PHI_FIELD(V2)-PHI0))/(QE*E1)))
                           FLUX3 = FLUX3 + AK &
                                 *(1 - EXP(-(QE*(V0+PHI_FIELD(V3)-PHI0))/(QE*E1)))

                           N2 = CUT_BIMAXWELL_FLUIDS%N2
                           E2 = CUT_BIMAXWELL_FLUIDS%E2

                           AK = -QE*N2/(EPS0*EPS_SCALING**2)*AREA*DT*SQRT(QE*E2/(2*PI*ME))

                           FLUX1 = FLUX1 + AK &
                                 *(1 - EXP(-(QE*(V0+PHI_FIELD(V1)-PHI0))/(QE*E2)))
                           FLUX2 = FLUX2 + AK &
                                 *(1 - EXP(-(QE*(V0+PHI_FIELD(V2)-PHI0))/(QE*E2)))
                           FLUX3 = FLUX3 + AK &
                                 *(1 - EXP(-(QE*(V0+PHI_FIELD(V3)-PHI0))/(QE*E2)))
                        END IF
                     END IF

                     IF (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC) THEN
                        SURFACE_CHARGE(V1) = SURFACE_CHARGE(V1) + (FLUX1/6.  + FLUX2/12. + FLUX3/12.)
                        SURFACE_CHARGE(V2) = SURFACE_CHARGE(V2) + (FLUX1/12. + FLUX2/6.  + FLUX3/12.)
                        SURFACE_CHARGE(V3) = SURFACE_CHARGE(V3) + (FLUX1/12. + FLUX2/12. + FLUX3/6.)

                     ELSE IF (GRID_BC(FACE_PG)%FIELD_BC == CONDUCTIVE_BC) THEN
                        IG = GRID_BC(FACE_PG)%CONDUCTIVE_PART_ID
                        VMN = CONNECTED_COND_SURFACES(IG)%MASTER_NODE
                        SURFACE_CHARGE(VMN) = SURFACE_CHARGE(VMN) + (FLUX1+FLUX2+FLUX3)/3.

                     ELSE IF (GRID_BC(FACE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                        FLUX1 = FLUX1/DT*(EPS0*EPS_SCALING**2)
                        FLUX2 = FLUX2/DT*(EPS0*EPS_SCALING**2)
                        FLUX3 = FLUX3/DT*(EPS0*EPS_SCALING**2)
                        GRID_BC(FACE_PG)%SPICE_NODE_CURRENT = GRID_BC(FACE_PG)%SPICE_NODE_CURRENT + (FLUX1+FLUX2+FLUX3)/3.
                     END IF
                  END IF
               END DO
            END IF
         END DO
      END IF

   END SUBROUTINE FLUID_ELECTRONS_SURFACE_CHARGING


   
   SUBROUTINE GET_FLUID_DENSITY

      IMPLICIT NONE

      INTEGER :: IC, IP, IFLUID, V
      REAL(KIND=8) :: N0, T0, PHI0, KAPPA

      IF (ALLOCATED(RHO_FLUID)) DEALLOCATE(RHO_FLUID)
      ALLOCATE(RHO_FLUID(NNODES))

      IF (DIMS == 1) THEN
         DO IC = 1, NCELLS
            IF (GRID_BC(U1D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
               DO IP = 1, 2
                  V = U1D_GRID%CELL_NODES(IP,IC)
                  DO IFLUID = 1, N_ELECTRON_FLUIDS
                     N0 = ELECTRON_FLUIDS(IFLUID)%N0
                     T0 = ELECTRON_FLUIDS(IFLUID)%T0
                     PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0

                     IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                        KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                        RHO_FLUID(V) = N0*(1-QE*(PHI_FIELD(V) - PHI0)/(KB*T0*(KAPPA-3./2.)))&
                        **(-KAPPA+1./2.)
                     ELSE
                        RHO_FLUID(V) = N0*EXP(QE*(PHI_FIELD(V) - PHI0)/(KB*T0))
                     END IF
                  END DO
               END DO
            END IF
         END DO
      ELSE IF (DIMS == 2) THEN
         DO IC=1, NCELLS
            IF (GRID_BC(U2D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
               DO IP = 1, 3
                  V = U2D_GRID%CELL_NODES(IP,IC)

                  DO IFLUID = 1, N_ELECTRON_FLUIDS
                     N0 = ELECTRON_FLUIDS(IFLUID)%N0
                     T0 = ELECTRON_FLUIDS(IFLUID)%T0
                     PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0

                     IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                        KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                        RHO_FLUID(V) = N0*(1-QE*(PHI_FIELD(V) - PHI0)/(KB*T0*(KAPPA-3./2.)))&
                        **(-KAPPA+1./2.)
                     ELSE
                        RHO_FLUID(V) = N0*EXP(QE*(PHI_FIELD(V) - PHI0)/(KB*T0))
                     END IF
                  END DO
               END DO
            END IF
         END DO
      ELSE IF (DIMS==3) THEN
         DO IC=1, NCELLS
            IF (GRID_BC(U3D_GRID%CELL_PG(IC))%VOLUME_BC .NE. SOLID) THEN
               DO IP = 1, 4
                  V = U3D_GRID%CELL_NODES(IP,IC)
                  DO IFLUID = 1, N_ELECTRON_FLUIDS
                     N0 = ELECTRON_FLUIDS(IFLUID)%N0
                     T0 = ELECTRON_FLUIDS(IFLUID)%T0
                     PHI0 = ELECTRON_FLUIDS(IFLUID)%PHI0

                     IF (INT(ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX) /= 0) THEN
                        KAPPA = ELECTRON_FLUIDS(IFLUID)%KAPPA_INDEX

                        RHO_FLUID(V) = N0*(1-QE*(PHI_FIELD(V) - PHI0)/(KB*T0*(KAPPA-3./2.)))&
                        **(-KAPPA+1./2.)
                     ELSE
                        RHO_FLUID(V) = N0*EXP(QE*(PHI_FIELD(V) - PHI0)/(KB*T0))
                     END IF
                  END DO
               END DO
            END IF
         END DO
      END IF

   END SUBROUTINE GET_FLUID_DENSITY



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE SETUP_POISSON -> Solves the Poisson equation with the RHS RHS !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE SETUP_POISSON

      IMPLICIT NONE

      CALL KSPDestroy(ksp,ierr)
      CALL KSPCreate(PETSC_COMM_WORLD,ksp,ierr)
      CALL KSPSetOperators(ksp,Amat,Amat,ierr)

      ! Set solver type to direct (LU). Could be MUMPS but must install with --download-mumps
      !CALL KSPGetPC(ksp,pc,ierr)
      !CALL PCSetType(pc,PCLU,ierr)
      CALL KSPSetFromOptions(ksp,ierr)

      !abstol = 1.d-15
      !rtol = 1.d-15
      !maxit = 50
      !CALL KSPSetTolerances(ksp,rtol,abstol,PETSC_DEFAULT_REAL,maxit,ierr)

   END SUBROUTINE SETUP_POISSON


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE SOLVE_POISSON -> Solves the Poisson equation with the RHS RHS !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE SOLVE_POISSON

      IMPLICIT NONE

      ! Solve the linear system  (Amat*PHI_FIELD = bvec)
      CALL KSPSolve(ksp,bvec,xvec,ierr)

      CALL KSPGetConvergedReason(ksp,reason,ierr)
      IF (MOD(tID, STATS_EVERY) .EQ. 0 .AND. PROC_ID == 0)  WRITE(*,*) 'KSPConvergedReason = ', reason

      CALL VecScatterCreateToAll(xvec,ctx,xvec_seq,ierr)
      CALL VecScatterBegin(ctx,xvec,xvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterEnd(ctx,xvec,xvec_seq,INSERT_VALUES,SCATTER_FORWARD,ierr)
      CALL VecScatterDestroy(ctx, ierr)

      CALL VecGetArrayRead(xvec_seq,PHI_FIELD_TEMP,ierr)
      IF (ALLOCATED(PHI_FIELD)) DEALLOCATE(PHI_FIELD)
      ALLOCATE(PHI_FIELD, SOURCE = PHI_FIELD_TEMP)
      CALL VecRestoreArrayRead(xvec_seq,PHI_FIELD_TEMP,ierr)

      CALL VecScatterDestroy(ctx,ierr)
      CALL VecDestroy(xvec_seq,ierr)

      IF (BOOL_CONDUCTIVE_BC) CALL ASSIGN_CONDUCTIVE_PHI

      !!CALL KSPDestroy(ksp,ierr)

      !CALL VecRestoreArrayRead(X_SEQ,PHI_FIELD,ierr)

      !IF (PROC_ID == 0) WRITE(*,*) 'Max PHI_FIELD= ', MAXVAL(PHI_FIELD), 'Min PHI_FIELD= ', MINVAL(PHI_FIELD)

   END SUBROUTINE SOLVE_POISSON


   SUBROUTINE COMPUTE_E_FIELD
      
      IMPLICIT NONE

      REAL(KIND=8) :: HX, HY
      INTEGER :: I, J, P, VP, ID
      INTEGER :: SIZE
      INTEGER :: ICENTER, INORTH, ISOUTH, IEAST, IWEST

      HX = (XMAX-XMIN)/DBLE(NX)
      HY = (YMAX-YMIN)/DBLE(NY)

      SIZE = NNODES

      ! Reshape the linear array into a 2D array
      IF (GRID_TYPE == UNSTRUCTURED) THEN

         ! Compute the electric field at grid points
         IF (DIMS == 1) THEN

            E_FIELD = 0.d0
            EBAR_FIELD = 0.d0
            DO I = 1, NCELLS
               DO P = 1, 2
                  VP = U1D_GRID%CELL_NODES(P,I)
                  E_FIELD(1,1,I) =    E_FIELD(1,1,I)    - PHI_FIELD(VP)   *U1D_GRID%BASIS_COEFFS(1,P,I)
                  EBAR_FIELD(1,1,I) = EBAR_FIELD(1,1,I) - PHIBAR_FIELD(VP)*U1D_GRID%BASIS_COEFFS(1,P,I)
               END DO
            END DO

         ELSE IF (DIMS == 2) THEN

            E_FIELD = 0.d0
            EBAR_FIELD = 0.d0
            DO I = 1, NCELLS
               DO ID = 1, 2
                  DO P = 1, 3
                     VP = U2D_GRID%CELL_NODES(P,I)
                     E_FIELD(ID,1,I) =    E_FIELD(ID,1,I)    - PHI_FIELD(VP)   *U2D_GRID%BASIS_COEFFS(ID,P,I)
                     EBAR_FIELD(ID,1,I) = EBAR_FIELD(ID,1,I) - PHIBAR_FIELD(VP)*U2D_GRID%BASIS_COEFFS(ID,P,I)
                  END DO
               END DO
            END DO

         ELSE IF (DIMS == 3) THEN

            E_FIELD = 0.d0
            EBAR_FIELD = 0.d0
            DO I = 1, NCELLS
               DO ID = 1, 3
                  DO P = 1, 4
                     VP = U3D_GRID%CELL_NODES(P,I)
                     E_FIELD(ID,1,I) =    E_FIELD(ID,1,I)    - PHI_FIELD(VP)   *U3D_GRID%BASIS_COEFFS(ID,P,I)
                     EBAR_FIELD(ID,1,I) = EBAR_FIELD(ID,1,I) - PHIBAR_FIELD(VP)*U3D_GRID%BASIS_COEFFS(ID,P,I)
                  END DO
               END DO
            END DO

         END IF

      ELSE
         ! Compute the electric field at grid points
         DO I = 0, NPX-1
            DO J = 0, NPY-1

               ICENTER = I+1 + NPX*J
               IEAST = I+2 + NPX*J
               IWEST = I   + NPX*J
               INORTH = I+1 + NPX*(J+1)
               ISOUTH = I+1 + NPX*(J-1)

               IF (I == 0) THEN ! Left boundary
                  IF (GRID_TYPE == RECTILINEAR_NONUNIFORM) HX = XSIZE(1)
                  E_FIELD(1,J,I) = (PHI_FIELD(ICENTER)-PHI_FIELD(IEAST))/HX
               ELSE IF (I == NPX-1) THEN ! Right boundary
                  IF (GRID_TYPE == RECTILINEAR_NONUNIFORM) HX = XSIZE(NPX-1)
                  E_FIELD(1,J,I) = (PHI_FIELD(IWEST)-PHI_FIELD(ICENTER))/HX
               ELSE ! Interior point
                  IF (GRID_TYPE == RECTILINEAR_NONUNIFORM) HX = 0.5*(XSIZE(I)+XSIZE(I+1))
                  E_FIELD(1,J,I) = 0.5*(PHI_FIELD(IWEST)-PHI_FIELD(IEAST))/HX
               END IF
               IF (DIMS == 2) THEN
                  IF (J == 0) THEN ! Bottom boundary
                     IF (GRID_TYPE == RECTILINEAR_NONUNIFORM) HY = YSIZE(1)
                     E_FIELD(2,J,I) = (PHI_FIELD(ICENTER)-PHI_FIELD(INORTH))/HY
                  ELSE IF (J == NPY-1) THEN ! Top boundary
                     IF (GRID_TYPE == RECTILINEAR_NONUNIFORM) HY = YSIZE(NPY-1)
                     E_FIELD(2,J,I) = (PHI_FIELD(ISOUTH)-PHI_FIELD(ICENTER))/HY
                  ELSE ! Interior point
                     IF (GRID_TYPE == RECTILINEAR_NONUNIFORM) HY = 0.5*(YSIZE(J)+YSIZE(J+1))
                     E_FIELD(2,J,I) = 0.5*(PHI_FIELD(ISOUTH)-PHI_FIELD(INORTH))/HY
                  END IF
               ELSE
                  E_FIELD(2,J,I) = 0.d0
               END IF
               E_FIELD(3,J,I) = 0.d0
            END DO
         END DO
         
      END IF

   END SUBROUTINE COMPUTE_E_FIELD


   SUBROUTINE COMPUTE_WEIGHTS(JP, WEIGHTS, INDICES, INDI, INDJ)

      IMPLICIT NONE

      INTEGER, INTENT(IN) :: JP
      REAL(KIND=8), DIMENSION(4), INTENT(OUT) :: WEIGHTS
      INTEGER, DIMENSION(4), INTENT(OUT) :: INDICES, INDI, INDJ
      REAL(KIND=8) :: XP, YP, CELL_XMIN, CELL_YMIN, FX, FY, HX, HY
      INTEGER :: IC, I, J

      XP = particles(JP)%X
      YP = particles(JP)%Y
      ! This is where we need the cell properties based on particle position
      ! With rectilinear non-uniform grid this has to be changed.
      IC = particles(JP)%IC
      IF (GRID_TYPE == RECTILINEAR_UNIFORM) THEN
         HX = (XMAX-XMIN)/DBLE(NX)
         HY = (YMAX-YMIN)/DBLE(NY)
         I = MOD(IC-1, NX)
         J = (IC-1)/NX
         CELL_XMIN = I * HX + XMIN
         CELL_YMIN = J * HY + YMIN
      ELSE
         I = MOD(IC-1, NX)
         J = (IC-1)/NX
         HX = XSIZE(I+1)
         HY = YSIZE(J+1)
         CELL_XMIN = XCOORD(I+1)
         CELL_YMIN = YCOORD(J+1)
      END IF
      FX = (particles(JP)%X - CELL_XMIN)/HX
      FY = (particles(JP)%Y - CELL_YMIN)/HY

      !WRITE(*,*) 'FX=', FX, ', FY=', FY ! DBDBDBDBDBDBDBDDBDBDBDBD
      !IF ((FX .LT. 0.) .OR. (FX .GT. 1.) .OR. (FY .LT. 0.) .OR. (FY .GT. 1.)) WRITE(*,*) 'Whoops!'

      ! Nodes numbering
      !     _________
      !  3 |         | 4   ^ Y
      !    |   CELL  |     |
      !    |    IC   |     |
      !  1 |_________| 2   |------> X
      !

      IF (DIMS == 2) THEN
         ! Row and column indices, starting from 0
         INDI(1) = I
         INDI(2) = I + 1
         INDI(3) = I
         INDI(4) = I + 1

         INDJ(1) = J
         INDJ(2) = J
         INDJ(3) = J + 1
         INDJ(4) = J + 1
         
         INDICES(1) = IC+J-1
         INDICES(2) = INDICES(1) + 1
         INDICES(3) = INDICES(1) + NX + 1
         INDICES(4) = INDICES(3) + 1

         WEIGHTS(1) = (1.-FX)*(1.-FY)
         WEIGHTS(2) = FX*(1.-FY)
         WEIGHTS(3) = (1.-FX)*FY
         WEIGHTS(4) = FX*FY

      ELSE
         ! Row and column indices, starting from 0
         INDI(1) = I
         INDI(2) = I + 1
         INDI(3) = -1
         INDI(4) = -1

         INDJ(1) = 0
         INDJ(2) = 0
         INDJ(3) = -1
         INDJ(4) = -1
      
         ! Left, right
         INDICES(1) = IC-1
         INDICES(2) = IC
         INDICES(4) = -1
         INDICES(3) = -1

         ! Left, right
         WEIGHTS(1) = (1.-FX)
         WEIGHTS(2) = FX
         WEIGHTS(3) = -1
         WEIGHTS(4) = -1
      END IF
   END SUBROUTINE COMPUTE_WEIGHTS




   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE DEPOSIT_CHARGE -> Deposits the charge of particles on grid points !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE DEPOSIT_CHARGE(part_adv)
      
      IMPLICIT NONE
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), INTENT(IN) :: part_adv
      INTEGER :: JP, I, J, IC, IG


      REAL(KIND=8) :: K, RHO_Q, CHARGE, BIAS_VOLTAGE
      REAL(KIND=8) :: VOL, CFNUM, SPWT
      REAL(KIND=8), DIMENSION(4) :: WEIGHTS
      INTEGER, DIMENSION(4) :: INDICES, INDI, INDJ
      INTEGER :: SIZE, P, VP, VMN
      INTEGER :: V1, V2, V3, V4
      REAL(KIND=8) :: PSIP

      INTEGER :: EDGE_PG
      REAL(KIND=8) :: AREA

      K = QE/(EPS0*EPS_SCALING**2) ! [V m] Elementary charge / Dielectric constant of vacuum

      RHS = 0.d0

      DO JP = 1, NP_PROC
         CHARGE = SPECIES(part_adv(JP)%S_ID)%CHARGE
         IF (ABS(CHARGE) .LT. 1.d-6) CYCLE
         SPWT = SPECIES(part_adv(JP)%S_ID)%SPWT

         IF (GRID_TYPE == UNSTRUCTURED) THEN 
            IC = part_adv(JP)%IC
            IF (DIMS == 1) THEN
               RHO_Q = K*CHARGE*FNUM*SPWT/(YMAX-YMIN)/(ZMAX-ZMIN)
               DO P = 1, 2
                  VP = U1D_GRID%CELL_NODES(P,IC) - 1
                  IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
                  PSIP = U1D_GRID%BASIS_COEFFS(1,P,IC)*part_adv(JP)%X &
                       + U1D_GRID%BASIS_COEFFS(2,P,IC)
                  RHS(VP) = RHS(VP) + RHO_Q*PSIP
               END DO
            ELSE IF (DIMS == 2) THEN
               RHO_Q = K*CHARGE*FNUM*SPWT/(ZMAX-ZMIN)
               DO P = 1, 3
                  VP = U2D_GRID%CELL_NODES(P,IC) - 1
                  IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
                  PSIP = U2D_GRID%BASIS_COEFFS(1,P,IC)*part_adv(JP)%X &
                       + U2D_GRID%BASIS_COEFFS(2,P,IC)*part_adv(JP)%Y &
                       + U2D_GRID%BASIS_COEFFS(3,P,IC)
                  RHS(VP) = RHS(VP) + RHO_Q*PSIP
               END DO
            ELSE IF (DIMS == 3) THEN
               RHO_Q = K*CHARGE*FNUM*SPWT
               DO P = 1, 4
                  VP = U3D_GRID%CELL_NODES(P,IC) - 1
                  IF (IS_CONDUCTIVE(VP)) VP = CONDUCTOR_NODEMAP(VP)
                  PSIP = U3D_GRID%BASIS_COEFFS(1,P,IC)*part_adv(JP)%X &
                       + U3D_GRID%BASIS_COEFFS(2,P,IC)*part_adv(JP)%Y &
                       + U3D_GRID%BASIS_COEFFS(3,P,IC)*part_adv(JP)%Z &
                       + U3D_GRID%BASIS_COEFFS(4,P,IC)
                  RHS(VP) = RHS(VP) + RHO_Q*PSIP
               END DO
            END IF

         ELSE

            CALL COMPUTE_WEIGHTS(JP, WEIGHTS, INDICES, INDI, INDJ)

   
            IF (GRID_TYPE == RECTILINEAR_UNIFORM .AND. DIMS == 2) THEN
               VOL = CELL_VOL
            ELSE IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 1) THEN
               VOL = U1D_GRID%CELL_VOLUMES(part_adv(JP)%IC)
            ELSE IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 2) THEN
               VOL = U2D_GRID%CELL_VOLUMES(part_adv(JP)%IC)
            ELSE IF (GRID_TYPE == UNSTRUCTURED .AND. DIMS == 3) THEN
               VOL = U3D_GRID%CELL_VOLUMES(part_adv(JP)%IC)
            END IF

            CFNUM = FNUM
            IF (BOOL_RADIAL_WEIGHTING) CFNUM = CELL_FNUM(part_adv(JP)%IC)         

            RHO_Q = -K*CHARGE*CFNUM*SPWT/VOL

            IF (DIMS == 2) THEN
               RHS(INDICES(1)) = RHS(INDICES(1)) + RHO_Q * WEIGHTS(1)
               RHS(INDICES(2)) = RHS(INDICES(2)) + RHO_Q * WEIGHTS(2)
               RHS(INDICES(3)) = RHS(INDICES(3)) + RHO_Q * WEIGHTS(3)
               RHS(INDICES(4)) = RHS(INDICES(4)) + RHO_Q * WEIGHTS(4)            
            ELSE
               RHS(INDICES(1)) = RHS(INDICES(1)) + RHO_Q * WEIGHTS(1)
               RHS(INDICES(2)) = RHS(INDICES(2)) + RHO_Q * WEIGHTS(2)
            END IF

         END IF
      END DO

      RHS = RHS + SURFACE_CHARGE

      SIZE = NNODES

      ! IF (PROC_ID .EQ. 0) THEN
      !    CALL MPI_REDUCE(MPI_IN_PLACE, RHS, SIZE, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      ! ELSE
      !    CALL MPI_REDUCE(RHS,          RHS, SIZE, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
      ! END IF

      ! CALL MPI_BCAST(RHS, SIZE, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

      CALL MPI_ALLREDUCE(MPI_IN_PLACE, RHS, SIZE, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)


      IF (BOOL_CONDUCTIVE_BC) THEN
         DO IG=1, N_CONNECTED_COND_SURFACES
            VMN = CONNECTED_COND_SURFACES(IG)%MASTER_NODE - 1
            ! RHS(VMN) = RHS(VMN) + CONNECTED_COND_SURFACES(IG)%SUM_METAL_CHARGE
            RHS(VMN) = RHS(VMN) + CONNECTED_COND_SURFACES(IG)%BIAS_RHS
         END DO
      END IF

      DO I = Istart, Iend-1
         IF (IS_DIRICHLET(I)) THEN
            val = DIRICHLET(I)
         ELSE IF (IS_NEUMANN(I)) THEN
            val = RHS(I) + NEUMANN(I)
         ELSE
            val = RHS(I)
         END IF

         CALL VecSetValue(bvec,I,val,INSERT_VALUES,ierr)
      END DO


      CALL VecAssemblyBegin(bvec,ierr)
      CALL VecAssemblyEnd(bvec,ierr)


      DO I = 0, NNODES-1
         IF (IS_DIRICHLET(I)) THEN
            RHS(I) = DIRICHLET(I)
         ELSE IF (IS_NEUMANN(I)) THEN
            RHS(I) = RHS(I) + NEUMANN(I)
         END IF
      END DO

   END SUBROUTINE DEPOSIT_CHARGE


   SUBROUTINE SET_WALL_POTENTIAL ! Call this before deposit_charge!

      IMPLICIT NONE
      INTEGER :: V1, V2, V3, V4, I, J, IG, EDGE_PG
      REAL(KIND=8) :: POTENTIAL

      LOGICAL :: USE_SPICE = .FALSE.
      CHARACTER(LEN=256) :: COMMAND, SUBCOMMAND, LINE
      INTEGER :: EXIT_CODE = 0
      INTEGER :: IOS
      INTEGER :: N_STR
      CHARACTER(LEN=80), ALLOCATABLE :: STRARRAY(:)
      CHARACTER(LEN=80) :: NODE_NAME

      DO I = 1, N_GRID_BC
         IF (GRID_BC(I)%FIELD_BC == SPICE_NODE_BC) USE_SPICE = .TRUE.
      END DO
      IF (USE_SPICE) THEN
         ! Gather the currents on physical groups that are nodes for SPICE
         COMMAND = 'ngspice'
         DO I = 1, N_GRID_BC
            IF (GRID_BC(I)%FIELD_BC .NE. SPICE_NODE_BC) CYCLE
            IF (PROC_ID .EQ. 0) THEN
               CALL MPI_REDUCE(MPI_IN_PLACE, GRID_BC(I)%SPICE_NODE_CURRENT, 1,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
               
               !OPEN(66341, FILE='currentdump', POSITION='append', STATUS='unknown', ACTION='write')
               !WRITE(66341,*) GRID_BC(I)%SPICE_NODE_CURRENT
               !CLOSE(66341)

               SUBCOMMAND = ''
               WRITE(SUBCOMMAND,'(A,A,A,ES0.7)') ' -D i', TRIM(GRID_BC(I)%PHYSICAL_GROUP_NAME), '=',GRID_BC(I)%SPICE_NODE_CURRENT
               COMMAND = TRIM(COMMAND)//SUBCOMMAND
            ELSE
               CALL MPI_REDUCE(GRID_BC(I)%SPICE_NODE_CURRENT, GRID_BC(I)%SPICE_NODE_CURRENT, 1,MPI_DOUBLE_PRECISION,MPI_SUM,0,&
               MPI_COMM_WORLD,ierr)
            END IF
            GRID_BC(I)%SPICE_NODE_CURRENT = 0.d0
         END DO
         IF (PROC_ID .EQ. 0) THEN
            IF (tID <= 1) THEN
               WRITE(SUBCOMMAND,'(A,ES0.7,A,ES0.7)') ' -D tsmall=', DT*0.01, ' -D tend=', DT*NT
               COMMAND = TRIM(COMMAND)//SUBCOMMAND
               COMMAND = TRIM(COMMAND)//' initial.cir >/dev/null 2>&1'
            ELSE
               !WRITE(SUBCOMMAND,'(A,ES0.7,A,ES0.7,A,ES0.7)') ' -D ti=', (tID-1)*DT, ' -D tf=', tID*DT, ' -D dt=', DT*0.01
               !WRITE(SUBCOMMAND,'(A,ES0.7,A,ES0.7,A,ES0.7)') ' -D ti=', 0.d0, ' -D tf=', DT, ' -D dt=', DT*0.01
               WRITE(SUBCOMMAND,'(A,ES0.7)') ' -D tf=', (tID-1)*DT
               COMMAND = TRIM(COMMAND)//SUBCOMMAND
               COMMAND = TRIM(COMMAND)//' update.cir >/dev/null 2>&1'
            END IF
            IF (MOD(tID, STATS_EVERY) .EQ. 0) WRITE(*,*) TRIM(COMMAND)
            CALL SYSTEM(TRIM(COMMAND), STATUS = EXIT_CODE)

            ! Open results file for reading
            OPEN(UNIT=50505, FILE='voltages', STATUS='old', IOSTAT=IOS)

            IF (IOS .NE. 0) THEN
               CALL ERROR_ABORT('Attention, voltages file not found! ABORTING.')
            ENDIF

            DO
               LINE = '' ! Init empty
               READ(50505,'(A)', IOSTAT=IOS) line ! Read line         

               IF (IOS < 0) EXIT

               CALL SPLIT_STR(line, ' ', STRARRAY, N_STR)

               IF (STRARRAY(1) .NE. '.ic') CYCLE
               NODE_NAME = STRARRAY(2)(INDEX(STRARRAY(2), '(')+1 : INDEX(STRARRAY(2), ')')-1)
               READ(STRARRAY(4),*) POTENTIAL

               DO I = 1, N_GRID_BC
                  IF (GRID_BC(I)%PHYSICAL_GROUP_NAME == NODE_NAME) THEN
                     IF (GRID_BC(I)%FIELD_BC == SPICE_NODE_BC) THEN
                        GRID_BC(I)%SPICE_NODE_POTENTIAL = POTENTIAL
                        IF (MOD(tID, STATS_EVERY) .EQ. 0) WRITE(*,*) 'Set node ', TRIM(NODE_NAME),&
                                                                     ' to ', POTENTIAL, ' V.'

                        !OPEN(66342, FILE='voltagedump', POSITION='append', STATUS='unknown', ACTION='write')
                        !WRITE(66342,*) POTENTIAL
                        !CLOSE(66342)
                     END IF
                  END IF
               END DO
            END DO

            CLOSE(50505)

         END IF
      END IF



      IF (GRID_TYPE == UNSTRUCTURED) THEN

         IF (DIMS == 1) THEN

            DO I = 1, NCELLS
               V1 = U1D_GRID%CELL_NODES(1,I)
               V2 = U1D_GRID%CELL_NODES(2,I)
               DO J = 1, 2
                  EDGE_PG = U1D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN

                        
                        IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL &
                                     + 0.5*GRID_BC(EDGE_PG)%WALL_RF_POTENTIAL*COS(2*PI*GRID_BC(EDGE_PG)%RF_FREQUENCY*tID*DT)
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL &
                                     + 0.5*GRID_BC(EDGE_PG)%WALL_RF_POTENTIAL*COS(2*PI*GRID_BC(EDGE_PG)%RF_FREQUENCY*tID*DT)
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%SPICE_NODE_POTENTIAL
                        END IF

                        IF (J==1) THEN
                           DIRICHLET(V1-1) = POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V2-1) = POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            END DO

         ELSE IF (DIMS == 2) THEN

            DO I = 1, NCELLS
               V1 = U2D_GRID%CELL_NODES(1,I)
               V2 = U2D_GRID%CELL_NODES(2,I)
               V3 = U2D_GRID%CELL_NODES(3,I)
               DO J = 1, 3
                  EDGE_PG = U2D_GRID%CELL_EDGES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN

                        
                        IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL &
                                     + 0.5*GRID_BC(EDGE_PG)%WALL_RF_POTENTIAL*COS(2*PI*GRID_BC(EDGE_PG)%RF_FREQUENCY*tID*DT)
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL &
                                     + 0.5*GRID_BC(EDGE_PG)%WALL_RF_POTENTIAL*COS(2*PI*GRID_BC(EDGE_PG)%RF_FREQUENCY*tID*DT)
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%SPICE_NODE_POTENTIAL
                        END IF

                        IF (J==1) THEN
                           DIRICHLET(V1-1) = POTENTIAL
                           DIRICHLET(V2-1) = POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.; IS_DIRICHLET(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V2-1) = POTENTIAL
                           DIRICHLET(V3-1) = POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.; IS_DIRICHLET(V3-1) = .TRUE.
                        ELSE
                           DIRICHLET(V3-1) = POTENTIAL
                           DIRICHLET(V1-1) = POTENTIAL
                           IS_DIRICHLET(V3-1) = .TRUE.; IS_DIRICHLET(V1-1) = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            END DO

         ELSE IF (DIMS == 3) THEN

            DO I = 1, NCELLS
               V1 = U3D_GRID%CELL_NODES(1,I)
               V2 = U3D_GRID%CELL_NODES(2,I)
               V3 = U3D_GRID%CELL_NODES(3,I)
               V4 = U3D_GRID%CELL_NODES(4,I)

               DO J = 1, 4
                  EDGE_PG = U3D_GRID%CELL_FACES_PG(J, I)
                  IF (EDGE_PG .NE. -1) THEN
                     IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC &
                         .OR. GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN


                        IF (GRID_BC(EDGE_PG)%FIELD_BC == DIRICHLET_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == RF_VOLTAGE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL &
                                       + 0.5*GRID_BC(EDGE_PG)%WALL_RF_POTENTIAL*COS(2*PI*GRID_BC(EDGE_PG)%RF_FREQUENCY*tID*DT)
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == DECOUPLED_RF_VOLTAGE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%WALL_POTENTIAL &
                                       + 0.5*GRID_BC(EDGE_PG)%WALL_RF_POTENTIAL*COS(2*PI*GRID_BC(EDGE_PG)%RF_FREQUENCY*tID*DT)
                        ELSE IF (GRID_BC(EDGE_PG)%FIELD_BC == SPICE_NODE_BC) THEN
                           POTENTIAL = GRID_BC(EDGE_PG)%SPICE_NODE_POTENTIAL
                        END IF

                        IF (J==1) THEN
                           DIRICHLET(V1-1) = POTENTIAL
                           DIRICHLET(V3-1) = POTENTIAL
                           DIRICHLET(V2-1) = POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                           IS_DIRICHLET(V2-1) = .TRUE.
                        ELSE IF (J==2) THEN
                           DIRICHLET(V1-1) = POTENTIAL
                           DIRICHLET(V2-1) = POTENTIAL
                           DIRICHLET(V4-1) = POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V2-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                        ELSE IF (J == 3) THEN
                           DIRICHLET(V2-1) = POTENTIAL
                           DIRICHLET(V3-1) = POTENTIAL
                           DIRICHLET(V4-1) = POTENTIAL
                           IS_DIRICHLET(V2-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                        ELSE
                           DIRICHLET(V1-1) = POTENTIAL
                           DIRICHLET(V4-1) = POTENTIAL
                           DIRICHLET(V3-1) = POTENTIAL
                           IS_DIRICHLET(V1-1) = .TRUE.
                           IS_DIRICHLET(V4-1) = .TRUE.
                           IS_DIRICHLET(V3-1) = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            END DO

         END IF

      END IF




   END SUBROUTINE SET_WALL_POTENTIAL














   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE ADVECT_CN_B -> Advects particles in the domain using a Crank-Nicholson scheme for fully implicit !
   ! with magnetic field                                                                                         !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE ADVECT_CN_B(part_adv, FINAL, COMPUTE_JACOBIAN, jac)

      ! This subroutine advects the particles belonging to the processor.
      ! Particles are advected for a timestep DT. A temporary variable DTRIM is
      ! used: if a collision with a wall happens, the wall_collision subroutine 
      ! is called, the free flight time before collision is computed, and then 
      ! advection is performed for the remaining time. ! TO BE IMPLEMENTED!
      !
      ! After the advection, periodic BCs are applied, so that the periodic 
      ! coordinates stay into the domain boundaries.
      !
      ! Finally, if particles are out of the domain (and it happens only if 
      ! the periodicity wasn't active for some direction), remove them. 

      IMPLICIT NONE

      Mat jac
      Mat dxde, dxdexmat, dxdeymat, dydexmat, dydeymat
      !PetscInt row
      PetscInt ncols
      PetscInt, pointer :: cols(:)
      PetscScalar, pointer :: dxdexvals(:), dxdeyvals(:), dydexvals(:), dydeyvals(:), vals(:)
      PetscInt first_row, last_row

      !PetscViewer  viewer

      LOGICAL, INTENT(IN) :: FINAL, COMPUTE_JACOBIAN
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: part_adv

      INTEGER      :: IP, IC, I, J, OLD_IC, JJ, SIZE
      INTEGER      :: BOUNDCOLL, FACE_PG, NEIGHBOR
      REAL(KIND=8) :: DTCOLL, TOTDTCOLL, rfp
      REAL(KIND=8) :: COEFA, COEFB, COEFC, DELTA, ALPHA, BETA, GAMMA, DTADV
      !REAL(KIND=8), DIMENSION(2) :: TEST
      REAL(KIND=8), DIMENSION(4) :: NORMX, NORMY, XW, YW, ZW, BOUNDPOS
      ! REAL(KIND=8) :: XCOLL, YCOLL, ZCOLL
      LOGICAL, DIMENSION(:), ALLOCATABLE :: REMOVE_PART
      REAL(KIND=8), DIMENSION(3) :: E, B
      REAL(KIND=8) ::V_PERP, VDUMMY, EROT, EVIB, VDOTN, WALL_TEMP
      INTEGER :: S_ID
      LOGICAL :: HASCOLLIDED
      REAL(KIND=8) :: EDGE_X1, EDGE_Y1, EDGE_X2, EDGE_Y2
      INTEGER, DIMENSION(:), ALLOCATABLE :: LOCAL_BOUNDARY_COLL_COUNT, LOCAL_WALL_COLL_COUNT
      REAL(KIND=8) :: WEIGHT_RATIO
      TYPE(PARTICLE_DATA_STRUCTURE) :: NEWparticle, particleNOW
      INTEGER, DIMENSION(3) :: NEXTVERT
      INTEGER, DIMENSION(8) :: EDGEINDEX
      REAL(KIND=8), DIMENSION(8) :: COLLTIMES
      INTEGER, DIMENSION(2000) :: EBARIDX
      REAL(KIND=8), DIMENSION(2000) :: DVXDEX, DVYDEX, DVXDEY, DVYDEY, DXDEX, DYDEX, DXDEY, DYDEY, DTDEX, DTDEY, &
      DTDEXPREC, DTDEYPREC, DALPHADEX, DALPHADEY, DBETADEX, DBETADEY, DGAMMADEX, DGAMMADEY
      REAL(KIND=8) :: NEWVX, NEWVY
      INTEGER :: LOC, NUMSTEPS, MAXNUMSTEPS
      REAL(KIND=8) :: VALXX, VALXY, VALYX, VALYY
      REAL(KIND=8) :: DPSI1DX, DPSI1DY, DPSI2DX, DPSI2DY, DPSI3DX, DPSI3DY, DPSJ1DX, DPSJ1DY, DPSJ2DX, DPSJ2DY, DPSJ3DX, DPSJ3DY
      INTEGER :: V1I, V2I, V3I, V1J, V2J, V3J
      REAL(KIND=8) :: X_TEMP, Y_TEMP, Z_TEMP, VX_TEMP, VY_TEMP, VZ_TEMP
      REAL(KIND=8), DIMENSION(3) :: FACE_NORMAL, FACE_TANG1, FACE_TANG2
      REAL(KIND=8) :: V_TANG1, V_TANG2
      REAL(KIND=8), DIMENSION(3) :: TANG1, TANG2
      REAL(KIND=8) :: VDOTTANG1, VRM, RN, R1, R2, THETA1, THETA2, DOT_NORM, VTANGENT
      INTEGER :: NI, NJ, VNI, VNJ
      REAL(KIND=8), DIMENSION(3) :: DIRB, VOLD, AMOVER, VMOVER
      REAL(KIND=8) :: QOM, NORMB, A, MAGB
      REAL(KIND=8) :: SPWT

      INTEGER :: NCROSSINGS

      INTEGER :: NCOLSXX, NCOLSXY, NCOLSYX, NCOLSYY
      INTEGER, DIMENSION(:), ALLOCATABLE :: COLSXX, COLSXY, COLSYX, COLSYY
      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: DXDEXV, DXDEYV, DYDEXV, DYDEYV

      REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: DXDEBAR, DVDEBAR

      LOGICAL :: FLUIDBOUNDARY
      INTEGER :: NEIGHBORPG
      REAL(KIND=8) :: CHARGE, K, PSIP, RHO_Q
      INTEGER :: VP

      REAL(KIND=8) :: SIGNED_DIST

      !REAL(KIND=8) :: CHECKVALUE

      ! IF (tID == 4 .AND. FINAL) THEN
      !    OPEN(66332, FILE='crossings', POSITION='append', STATUS='unknown', ACTION='write')
      ! END IF

      IF (JACOBIAN_TYPE .NE. 3) CALL ERROR_ABORT('Jacobian type not supported.')

      SIZE = NCELLS

      MAXNUMSTEPS = 0


      !E = [0.d0, 0.d0, 0.d0]
      !B = [0.d0, 0.d0, 0.d0]

      NEXTVERT = [2,3,1]
      EDGEINDEX = [1,1,2,2,3,3,4,4]

      NORMX = [ 1., -1., 0., 0. ]
      NORMY = [ 0., 0., 1., -1. ]

      XW = [ XMIN, XMAX, XMIN, XMAX ]
      YW = [ YMAX, YMIN, YMIN, YMAX ]
      ZW = [ 0., 0., 0., 0. ]

      BOUNDPOS = [ XMIN, XMAX, YMIN, YMAX ]

      ALLOCATE(REMOVE_PART(NP_PROC))
      
      ALLOCATE(LOCAL_BOUNDARY_COLL_COUNT(4*N_SPECIES))
      LOCAL_BOUNDARY_COLL_COUNT = 0
      ALLOCATE(LOCAL_WALL_COLL_COUNT(N_WALLS*N_SPECIES))
      LOCAL_WALL_COLL_COUNT = 0

      FIELD_POWER = 0

      DO IP = 1, NP_PROC
         NCROSSINGS = 0
         REMOVE_PART(IP) = .FALSE.
         IC = part_adv(IP)%IC



         ! ! Update velocity

         ! V_NEW(1) = part_adv(IP)%VX
         ! V_NEW(2) = part_adv(IP)%VY
         ! V_NEW(3) = part_adv(IP)%VZ

         ! IF (PIC_TYPE .NE. NONE) THEN
         !    !PHIBAR_FIELD = 0.d0
         !    !EBAR_FIELD = 0.d0
         !    CALL APPLY_E_FIELD(IP, E)
         !    !CALL APPLY_RF_E_FIELD(IP, E)
            


         !    V_OLD(1) = part_adv(IP)%VX
         !    V_OLD(2) = part_adv(IP)%VY
         !    V_OLD(3) = part_adv(IP)%VZ

         !    CALL UPDATE_VELOCITY_BORIS(part_adv(IP)%DTRIM, V_OLD, V_NEW, &
         !    SPECIES(part_adv(IP)%S_ID)%CHARGE, SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS, &
         !    E, B)

         !    ! Assign v^n to the particle, for simplicity
         !    !part_adv(IP)%VX = 0.5*(V_OLD(1) + V_NEW(1))
         !    !part_adv(IP)%VY = 0.5*(V_OLD(2) + V_NEW(2))
         !    !part_adv(IP)%VZ = 0.5*(V_OLD(3) + V_NEW(3))
         !    part_adv(IP)%VX = V_NEW(1)
         !    part_adv(IP)%VY = V_NEW(2)
         !    part_adv(IP)%VZ = V_NEW(3)
         ! END IF



         ! ! Forced electric field
         ! E = [3000.d0, 0.d0, 0.d0]
            


         ! V_OLD(1) = part_adv(IP)%VX
         ! V_OLD(2) = part_adv(IP)%VY
         ! V_OLD(3) = part_adv(IP)%VZ

         ! CALL UPDATE_VELOCITY_BORIS(DT, V_OLD, V_NEW, &
         ! SPECIES(part_adv(IP)%S_ID)%CHARGE, SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS, &
         ! E, B)

         ! ! Assign v^n to the particle, for simplicity
         ! !part_adv(IP)%VX = 0.5*(V_OLD(1) + V_NEW(1))
         ! !part_adv(IP)%VY = 0.5*(V_OLD(2) + V_NEW(2))
         ! !part_adv(IP)%VZ = 0.5*(V_OLD(3) + V_NEW(3))
         ! part_adv(IP)%VX = V_NEW(1)
         ! part_adv(IP)%VY = V_NEW(2)
         ! part_adv(IP)%VZ = V_NEW(3)

         ! ! End forced electric field.



         HASCOLLIDED = .FALSE.
         TOTDTCOLL = 0.
         DO WHILE (part_adv(IP)%DTRIM .GT. 0.) ! Repeat the procedure until step is done

            DTCOLL = part_adv(IP)%DTRIM ! Looking for collisions within the remaining time
            ! ______ ADVECTION ______
            IF (PIC_TYPE .NE. NONE) THEN
               E = EBAR_FIELD(:, 1, IC) ! CALL APPLY_E_FIELD(IP, E)
               
               B = 0
               B = B + EXTERNAL_B_FIELD
               ! CALL APPLY_RF_EB_FIELD(part_adv, IP, E, B)

            ELSE
               E = 0
               B = 0
            END IF
            !WRITE(*,*) 'Field on particle ', IP, ' on proc ', PROC_ID, ' in cell ', IC, ' is ', E

            IF (GRID_TYPE == UNSTRUCTURED) THEN
               !WRITE(*,*) 'Moving particle ', IP, ' for ', DTCOLL, ' s. Position: ', part_adv(IP)%X, part_adv(IP)%Y,&
               !' velocity: ', part_adv(IP)%VX, part_adv(IP)%VY
               ! For unstructured, we only need to check the boundaries of the cell.

               ! The new C-N procedure with uniform E field.
               IF (DIMS == 1) THEN
                  CALL ERROR_ABORT('Not implemented!')
               ELSE IF (DIMS == 2) THEN
                  CALL ERROR_ABORT('Not implemented!')
                  COLLTIMES = -1.d0
                  DO I = 1, 3
                     J = NEXTVERT(I)
                     EDGE_X1 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(I,IC))
                     EDGE_Y1 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(I,IC))
                     EDGE_X2 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(J,IC))
                     EDGE_Y2 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(J,IC))
                     !IF (EDGE_X2 == EDGE_X1) THEN
                     !   COEFB = 0; COEFA = 1; COEFC = - EDGE_X1
                     !ELSE IF (EDGE_Y2 == EDGE_Y1) THEN
                     !   COEFA = 0; COEFB = 1; COEFC = - EDGE_Y1
                     !ELSE
                     !   COEFA = (EDGE_Y2-EDGE_Y1)
                     !   COEFB = (EDGE_X1-EDGE_X2)
                     !   COEFC = (EDGE_X2 - EDGE_X1) * EDGE_Y1 - (EDGE_Y2 - EDGE_Y1) * EDGE_X1
                     !   !COEFA = 1
                     !   !COEFB = (EDGE_X1-EDGE_X2)/(EDGE_Y2-EDGE_Y1)
                     !   !COEFC = - COEFB * EDGE_Y1 - EDGE_X1
                     !END IF

                     COEFA = (EDGE_Y2-EDGE_Y1)
                     COEFB = (EDGE_X1-EDGE_X2)
                     !COEFC = (EDGE_X2 - EDGE_X1) * EDGE_Y1 - (EDGE_Y2 - EDGE_Y1) * EDGE_X1
                     COEFC = EDGE_Y1*EDGE_X2 - EDGE_X1*EDGE_Y2

                     IF (PIC_TYPE .NE. NONE) THEN
                        ALPHA = 0.5*SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS* &
                              (COEFA*E(1) + COEFB*E(2))
                     ELSE
                        ALPHA = 0.d0
                     END IF

                     BETA = COEFA*part_adv(IP)%VX + COEFB*part_adv(IP)%VY
                     GAMMA = COEFA*part_adv(IP)%X + COEFB*part_adv(IP)%Y + COEFC

                     COLLTIMES(2*(I-1) + 1:2*I) = SOLVE_QUADRATIC(ALPHA, BETA, GAMMA)
                     ! IF (ALPHA == 0.d0) THEN
                     !    COLLTIMES(2*(I-1) + 1) = - GAMMA/BETA
                     ! ELSE
                     !    DELTA = BETA*BETA - 4.0*ALPHA*GAMMA
                     !    IF (DELTA >= 0.d0) THEN
                     !       COLLTIMES(2*(I-1) + 1) = 0.5*(-BETA - SQRT(DELTA))/ALPHA
                     !       COLLTIMES(2*I) =         0.5*(-BETA + SQRT(DELTA))/ALPHA
                     !    END IF
                     ! END IF
                  END DO

                  ! Find which collision happens first.
                  DTCOLL = part_adv(IP)%DTRIM
                  BOUNDCOLL = -1
                  DO I = 1, 6
                     IF (COLLTIMES(I) > 0 .AND. COLLTIMES(I) < DTCOLL) THEN


                        X_TEMP = part_adv(IP)%X
                        Y_TEMP = part_adv(IP)%Y
                        Z_TEMP = part_adv(IP)%Z

                        VX_TEMP = part_adv(IP)%VX
                        VY_TEMP = part_adv(IP)%VY
                        VZ_TEMP = part_adv(IP)%VZ

                        CALL MOVE_PARTICLE_CN(part_adv, IP, E, COLLTIMES(I))
                        J = EDGEINDEX(I)


                        ! ! A small check that we actually found an intersection.

                        ! JJ = NEXTVERT(J)
                        ! EDGE_X1 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(J,IC))
                        ! EDGE_Y1 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(J,IC))
                        ! EDGE_X2 = U2D_GRID%NODE_COORDS(1, U2D_GRID%CELL_NODES(JJ,IC))
                        ! EDGE_Y2 = U2D_GRID%NODE_COORDS(2, U2D_GRID%CELL_NODES(JJ,IC))

                        ! COEFA = (EDGE_Y2-EDGE_Y1)
                        ! COEFB = (EDGE_X1-EDGE_X2)
                        ! COEFC = (EDGE_X2 - EDGE_X1) * EDGE_Y1 - (EDGE_Y2 - EDGE_Y1) * EDGE_X1
                        ! WRITE(*,*) (COEFA*part_adv(IP)%X + COEFB*part_adv(IP)%Y + COEFC)/(ABS(COEFA)+ABS(COEFB)+ABS(COEFC))
                        ! ! End of the small check.
                        
                        IF ((part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC)) > 0) THEN
                           ! Velocity pre-rotation points outwards.
                           DTCOLL = COLLTIMES(I)
                           BOUNDCOLL = J
                           IF (AXI) THEN
                              CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                              IF ((part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) &
                                 + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC)) < 0) THEN
                                 ! After rotation the velocity points back into the cell.
                                 ! We should move without applying the boundary conditions, and start again from there.
                                 BOUNDCOLL = 0
                                 !WRITE(*,*) 'This happened to particle with id ', part_adv(IP)%ID, ' and V dot N was ', &
                                 !(part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC))
                                 ! We should move without applying the boundary conditions, and start again from there.
                              END IF
                           END IF
                        ELSE
                           IF (AXI) THEN
                              CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                              IF ((part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) &
                                 + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC)) > 0) THEN
                                 ! After rotation the velocity points out of the cell.
                                 DTCOLL = COLLTIMES(I)
                                 BOUNDCOLL = J
                                 !WRITE(*,*) 'The opposite happened to particle with id ', part_adv(IP)%ID, ' and V dot N was ', &
                                 !(part_adv(IP)%VX*U2D_GRID%EDGE_NORMAL(1,J,IC) + part_adv(IP)%VY*U2D_GRID%EDGE_NORMAL(2,J,IC))
                                 ! We should move without applying the boundary conditions, and start again from there.
                              END IF
                           END IF
                        END IF

                        part_adv(IP)%X = X_TEMP
                        part_adv(IP)%Y = Y_TEMP
                        part_adv(IP)%Z = Z_TEMP

                        part_adv(IP)%VX = VX_TEMP
                        part_adv(IP)%VY = VY_TEMP
                        part_adv(IP)%VZ = VZ_TEMP

                     END IF
                  END DO
               ELSE IF (DIMS == 3) THEN
                  QOM = SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS
                  A = 0.5*QOM*part_adv(IP)%DTRIM
                  NORMB = NORM2(B)
                  IF (NORMB == 0) THEN
                     DIRB = [1,0,0]
                     MAGB = 0
                  ELSE
                     DIRB = B/NORMB
                     MAGB = (A*A*NORMB*NORMB)/(1 + A*A*NORMB*NORMB)
                  END IF
                  VOLD = [part_adv(IP)%VX, part_adv(IP)%VY, part_adv(IP)%VZ]

                  COLLTIMES = -1.d0
                  DO I = 1, 4
                     IF (PIC_TYPE .NE. NONE) THEN
                        IF (NORMB == 0) THEN
                           AMOVER = QOM*E
                        ELSE
                           AMOVER = (1-MAGB)*QOM*(E+CROSS(VOLD,B)) + MAGB*QOM*DOT(E,DIRB)*DIRB
                        END IF
                        ALPHA = 0.5*(U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*AMOVER(1) &
                                   + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*AMOVER(2) &
                                   + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*AMOVER(3))
                     ELSE
                        ALPHA = 0.d0
                     END IF
                     IF (NORMB == 0) THEN
                        VMOVER = VOLD
                     ELSE
                        VMOVER = (1-MAGB)*VOLD + MAGB*(CROSS(E,B)/(NORMB*NORMB) + DOT(VOLD,DIRB)*DIRB)
                     END IF
                     BETA = U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*VMOVER(1) &
                          + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*VMOVER(2) &
                          + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*VMOVER(3)

                     GAMMA = U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*part_adv(IP)%X &
                           + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*part_adv(IP)%Y &
                           + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*part_adv(IP)%Z &
                           + U3D_GRID%CELL_FACES_COEFFS(4,I,IC)

                     COLLTIMES(2*(I-1) + 1:2*I) = SOLVE_QUADRATIC(ALPHA, BETA, GAMMA)
                     ! IF (ALPHA == 0.d0) THEN
                     !    COLLTIMES(2*(I-1) + 1) = - GAMMA/BETA
                     ! ELSE
                     !    DELTA = BETA*BETA - 4.0*ALPHA*GAMMA
                     !    IF (DELTA >= 0.d0) THEN
                     !       COLLTIMES(2*(I-1) + 1) = 0.5*(-BETA - SQRT(DELTA))/ALPHA
                     !       COLLTIMES(2*I) =         0.5*(-BETA + SQRT(DELTA))/ALPHA
                     !    END IF
                     ! END IF
                  END DO

                  ! Find which collision happens first.
                  DTCOLL = part_adv(IP)%DTRIM
                  BOUNDCOLL = -1
                  DO I = 1, 8
                     IF (COLLTIMES(I) > 0 .AND. COLLTIMES(I) <= DTCOLL) THEN


                        X_TEMP = part_adv(IP)%X
                        Y_TEMP = part_adv(IP)%Y
                        Z_TEMP = part_adv(IP)%Z

                        VX_TEMP = part_adv(IP)%VX
                        VY_TEMP = part_adv(IP)%VY
                        VZ_TEMP = part_adv(IP)%VZ

                        CALL MOVE_PARTICLE_CN_B(part_adv, IP, E, B, MAGB, COLLTIMES(I))
                        J = EDGEINDEX(I)

                        ! ! A small check that we actually found an intersection.
                        ! CHECKVALUE = U3D_GRID%CELL_FACES_COEFFS(1,J,IC)*part_adv(IP)%X &
                        ! + U3D_GRID%CELL_FACES_COEFFS(2,J,IC)*part_adv(IP)%Y &
                        ! + U3D_GRID%CELL_FACES_COEFFS(3,J,IC)*part_adv(IP)%Z &
                        ! + U3D_GRID%CELL_FACES_COEFFS(4,J,IC)
                        ! IF (ABS(CHECKVALUE) > 1.0d-12) WRITE(*,*) 'Checkvalue too large! = ', CHECKVALUE
                        ! ! End of the small check.
                        
                        IF ((part_adv(IP)%VX*U3D_GRID%FACE_NORMAL(1,J,IC) &
                           + part_adv(IP)%VY*U3D_GRID%FACE_NORMAL(2,J,IC) &
                           + part_adv(IP)%VZ*U3D_GRID%FACE_NORMAL(3,J,IC)) > 0) THEN
                           DTCOLL = COLLTIMES(I)
                           BOUNDCOLL = J
                        END IF

                        part_adv(IP)%X = X_TEMP
                        part_adv(IP)%Y = Y_TEMP
                        part_adv(IP)%Z = Z_TEMP

                        part_adv(IP)%VX = VX_TEMP
                        part_adv(IP)%VY = VY_TEMP
                        part_adv(IP)%VZ = VZ_TEMP

                     END IF
                  END DO
               END IF



               ! Do the advection
               IF (BOUNDCOLL > 0) THEN
                  CALL MOVE_PARTICLE_CN_B(part_adv, IP, E, B, MAGB, DTCOLL)
                  IF (AXI .AND. DIMS == 2) CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                  part_adv(IP)%DTRIM = part_adv(IP)%DTRIM - DTCOLL

                  FLUIDBOUNDARY = .FALSE.
                  IF (DIMS == 1) THEN
                     NEIGHBOR = U1D_GRID%CELL_NEIGHBORS(BOUNDCOLL, IC)
                     IF (NEIGHBOR == -1) THEN
                        FLUIDBOUNDARY = .TRUE.
                     ELSE
                        NEIGHBORPG = U1D_GRID%CELL_PG(NEIGHBOR)
                        IF (NEIGHBORPG .NE. -1) THEN
                           IF (GRID_BC(NEIGHBORPG)%VOLUME_BC == SOLID) FLUIDBOUNDARY = .TRUE.
                        END IF
                     END IF

                     FACE_PG = U1D_GRID%CELL_EDGES_PG(BOUNDCOLL, IC)
                     FACE_NORMAL = U1D_GRID%EDGE_NORMAL(:,BOUNDCOLL,IC)
                     FACE_TANG1 = [0.d0, FACE_NORMAL(1), 0.d0]
                     FACE_TANG2 = [0.d0, 0.d0, 1.d0]
                  ELSE IF (DIMS == 2) THEN
                     NEIGHBOR = U2D_GRID%CELL_NEIGHBORS(BOUNDCOLL, IC)
                     IF (NEIGHBOR == -1) THEN
                        FLUIDBOUNDARY = .TRUE.
                     ELSE
                        NEIGHBORPG = U2D_GRID%CELL_PG(NEIGHBOR)
                        IF (NEIGHBORPG .NE. -1) THEN
                           IF (GRID_BC(NEIGHBORPG)%VOLUME_BC == SOLID) FLUIDBOUNDARY = .TRUE.
                        END IF
                     END IF

                     FACE_PG = U2D_GRID%CELL_EDGES_PG(BOUNDCOLL, IC)
                     FACE_NORMAL = U2D_GRID%EDGE_NORMAL(:,BOUNDCOLL,IC)
                     FACE_TANG1 = [-FACE_NORMAL(2), FACE_NORMAL(1), 0.d0]
                     FACE_TANG2 = [0.d0, 0.d0, 1.d0]
                  ELSE IF (DIMS == 3) THEN
                     NEIGHBOR = U3D_GRID%CELL_NEIGHBORS(BOUNDCOLL, IC)
                     IF (NEIGHBOR == -1) THEN
                        FLUIDBOUNDARY = .TRUE.
                     ELSE
                        NEIGHBORPG = U3D_GRID%CELL_PG(NEIGHBOR)
                        IF (NEIGHBORPG .NE. -1) THEN
                           IF (GRID_BC(NEIGHBORPG)%VOLUME_BC == SOLID) FLUIDBOUNDARY = .TRUE.
                        END IF
                     END IF
                     
                     FACE_PG = U3D_GRID%CELL_FACES_PG(BOUNDCOLL, IC)
                     FACE_NORMAL = U3D_GRID%FACE_NORMAL(:,BOUNDCOLL,IC)
                     FACE_TANG1 = U3D_GRID%FACE_TANG1(:,BOUNDCOLL,IC)
                     FACE_TANG2 = U3D_GRID%FACE_TANG2(:,BOUNDCOLL,IC)
                  END IF

                  ! Move to new cell
                  IF (FLUIDBOUNDARY) THEN
                     ! The particle is at the boundary of the domain
                     IF (FACE_PG .NE. -1) THEN

                        IF (GRID_BC(FACE_PG)%DUMP_FLUXES .AND. (tID .GE. DUMP_BOUND_START)) THEN
                           particleNOW = particles(IP)
                           CALL ADD_PARTICLE_ARRAY(particleNOW, NP_DUMP_PROC, part_dump)
                        END IF

                        CHARGE = SPECIES(part_adv(IP)%S_ID)%CHARGE
                        SPWT = SPECIES(part_adv(IP)%S_ID)%SPWT
                        IF (GRID_BC(FACE_PG)%FIELD_BC == DIELECTRIC_BC .AND. ABS(CHARGE) .GE. 1.d-6 .AND. FINAL) THEN
                           K = QE/(EPS0*EPS_SCALING**2)
                           IF (DIMS == 1) THEN
                              RHO_Q = K*CHARGE*FNUM*SPWT/(ZMAX-ZMIN)
                              DO I = 1, 2
                                 VP = U1D_GRID%CELL_NODES(I,IC)
                                 PSIP = U1D_GRID%BASIS_COEFFS(1,I,IC)*part_adv(IP)%X &
                                      + U1D_GRID%BASIS_COEFFS(2,I,IC)
                                 SURFACE_CHARGE(VP) = SURFACE_CHARGE(VP) + RHO_Q*PSIP
                              END DO
                           ELSE IF (DIMS == 2) THEN
                              RHO_Q = K*CHARGE*FNUM*SPWT/(ZMAX-ZMIN)
                              DO I = 1, 3
                                 VP = U2D_GRID%CELL_NODES(I,IC)
                                 PSIP = U2D_GRID%BASIS_COEFFS(1,I,IC)*part_adv(IP)%X &
                                      + U2D_GRID%BASIS_COEFFS(2,I,IC)*part_adv(IP)%Y &
                                      + U2D_GRID%BASIS_COEFFS(3,I,IC)
                                 SURFACE_CHARGE(VP) = SURFACE_CHARGE(VP) + RHO_Q*PSIP
                              END DO
                           ELSE IF (DIMS == 3) THEN
                              RHO_Q = K*CHARGE*FNUM*SPWT
                              DO I = 1, 4
                                 VP = U3D_GRID%CELL_NODES(I,IC)
                                 PSIP = U3D_GRID%BASIS_COEFFS(1,I,IC)*part_adv(IP)%X &
                                      + U3D_GRID%BASIS_COEFFS(2,I,IC)*part_adv(IP)%Y &
                                      + U3D_GRID%BASIS_COEFFS(3,I,IC)*part_adv(IP)%Z &
                                      + U3D_GRID%BASIS_COEFFS(4,I,IC)
                                 SURFACE_CHARGE(VP) = SURFACE_CHARGE(VP) + RHO_Q*PSIP
                              END DO
                           END IF
                        END IF

                        ! Apply particle boundary condition
                        IF (GRID_BC(FACE_PG)%PARTICLE_BC(part_adv(IP)%S_ID) == SPECULAR) THEN
                           IF (GRID_BC(FACE_PG)%REACT) THEN
                              CALL WALL_REACT(part_adv, IP, REMOVE_PART(IP))
                           END IF
                           
                           VDOTN = part_adv(IP)%VX*FACE_NORMAL(1) &
                                 + part_adv(IP)%VY*FACE_NORMAL(2) &
                                 + part_adv(IP)%VZ*FACE_NORMAL(3)
                           part_adv(IP)%VX = part_adv(IP)%VX - 2.*VDOTN*FACE_NORMAL(1)
                           part_adv(IP)%VY = part_adv(IP)%VY - 2.*VDOTN*FACE_NORMAL(2)
                           part_adv(IP)%VZ = part_adv(IP)%VZ - 2.*VDOTN*FACE_NORMAL(3)
                        ELSE IF (GRID_BC(FACE_PG)%PARTICLE_BC(part_adv(IP)%S_ID) == DIFFUSE) THEN
                           IF (GRID_BC(FACE_PG)%REACT) THEN
                              CALL WALL_REACT(part_adv, IP, REMOVE_PART(IP))
                           END IF

                           S_ID = part_adv(IP)%S_ID
                           WALL_TEMP = GRID_BC(FACE_PG)%WALL_TEMP
                           CALL MAXWELL(0.d0, 0.d0, 0.d0, &
                           WALL_TEMP, WALL_TEMP, WALL_TEMP, &
                           VDUMMY, V_TANG1, V_TANG2, SPECIES(S_ID)%MOLECULAR_MASS)

                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%ROTDOF, WALL_TEMP, EROT)
                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%VIBDOF, WALL_TEMP, EVIB)
                                          
                           V_PERP = FLX(0.d0, WALL_TEMP, SPECIES(S_ID)%MOLECULAR_MASS)


                           part_adv(IP)%VX = - V_PERP*FACE_NORMAL(1) &
                                             - V_TANG1*FACE_TANG1(1) &
                                             - V_TANG2*FACE_TANG2(1)
                           part_adv(IP)%VY = - V_PERP*FACE_NORMAL(2) &
                                             - V_TANG1*FACE_TANG1(2) &
                                             - V_TANG2*FACE_TANG2(2)
                           part_adv(IP)%VZ = - V_PERP*FACE_NORMAL(3) &
                                             - V_TANG1*FACE_TANG1(3) &
                                             - V_TANG2*FACE_TANG2(3)
                           
                           part_adv(IP)%EROT = EROT
                           part_adv(IP)%EVIB = EVIB

                        ELSE IF (GRID_BC(FACE_PG)%PARTICLE_BC(part_adv(IP)%S_ID) == CLL) THEN
                           IF (GRID_BC(FACE_PG)%REACT) THEN
                              CALL WALL_REACT(part_adv, IP, REMOVE_PART(IP))
                           END IF

                           VDOTN = part_adv(IP)%VX*FACE_NORMAL(1) &
                                 + part_adv(IP)%VY*FACE_NORMAL(2) &
                                 + part_adv(IP)%VZ*FACE_NORMAL(3)

                           TANG1(1) = part_adv(IP)%VX - VDOTN*FACE_NORMAL(1)
                           TANG1(2) = part_adv(IP)%VY - VDOTN*FACE_NORMAL(2)
                           TANG1(3) = part_adv(IP)%VZ - VDOTN*FACE_NORMAL(3)

                           TANG1 = TANG1/NORM2(TANG1)

                           TANG2 = CROSS(FACE_NORMAL, TANG1)

                           VDOTTANG1 = part_adv(IP)%VX*TANG1(1) &
                                     + part_adv(IP)%VY*TANG1(2) &
                                     + part_adv(IP)%VZ*TANG1(3)

                           S_ID = part_adv(IP)%S_ID
                           WALL_TEMP = GRID_BC(FACE_PG)%WALL_TEMP

                           VRM = SQRT(2.*KB*WALL_TEMP/SPECIES(S_ID)%MOLECULAR_MASS)

                           ! Normal velocity for the CLL model
                           RN = rf()
                           DO WHILE (RN < 1.0D-13)
                              RN = rf()
                           END DO
                           R1 = SQRT(-GRID_BC(FACE_PG)%ACC_N*LOG(RN))
                           THETA1 = 2.*PI*rf()
                           DOT_NORM = VDOTN/VRM * SQRT(1 - GRID_BC(FACE_PG)%ACC_N)
                           V_PERP = VRM * SQRT(R1*R1 + DOT_NORM*DOT_NORM + 2.*R1*DOT_NORM*COS(THETA1))

                           ! Tangential velocity for the CLL model
                           RN = rf()
                           DO WHILE (RN < 1.0D-13)
                              RN = rf()
                           END DO         
                           R2 = SQRT(-GRID_BC(FACE_PG)%ACC_T*LOG(RN))
                           THETA2 = 2.*PI*rf()
                           VTANGENT = VDOTTANG1/VRM * SQRT(1 - GRID_BC(FACE_PG)%ACC_T)
                           V_TANG1 = VRM * (VTANGENT + R2 * COS(THETA2))
                           V_TANG2 = VRM * R2 * SIN(THETA2)

                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%ROTDOF, WALL_TEMP, EROT)
                           CALL INTERNAL_ENERGY(SPECIES(S_ID)%VIBDOF, WALL_TEMP, EVIB)

                           part_adv(IP)%VX = V_PERP*FACE_NORMAL(1) &
                                           + V_TANG1*TANG1(1) &
                                           + V_TANG2*TANG2(1)
                           part_adv(IP)%VY = V_PERP*FACE_NORMAL(2) &
                                           + V_TANG1*TANG1(2) &
                                           + V_TANG2*TANG2(2)
                           part_adv(IP)%VZ = V_PERP*FACE_NORMAL(3) &
                                           + V_TANG1*TANG1(3) &
                                           + V_TANG2*TANG2(3)
                           
                           part_adv(IP)%EROT = EROT
                           part_adv(IP)%EVIB = EVIB

                        ELSE
                           REMOVE_PART(IP) = .TRUE.
                           part_adv(IP)%DTRIM = 0.d0
                        END IF
                     ELSE
                        REMOVE_PART(IP) = .TRUE.
                        part_adv(IP)%DTRIM = 0.d0
                     END IF
                  ELSE
                     ! The particle is crossing to another cell
                     part_adv(IP)%IC = NEIGHBOR
                     IC = NEIGHBOR
                     NCROSSINGS = NCROSSINGS + 1
                     !WRITE(*,*) 'moved particle to cell: ', IC
                  END IF
               ELSE IF (BOUNDCOLL == 0) THEN
                  CALL MOVE_PARTICLE_CN_B(part_adv, IP, E, B, MAGB, DTCOLL)
                  IF (AXI .AND. DIMS == 2) CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                  part_adv(IP)%DTRIM = part_adv(IP)%DTRIM - DTCOLL
               ELSE
                  ! The particle stays within the current cell. End of the motion.
                  CALL MOVE_PARTICLE_CN_B(part_adv, IP, E, B, MAGB, part_adv(IP)%DTRIM)
                  IF (AXI .AND. DIMS == 2) CALL AXI_ROTATE_VELOCITY(part_adv, IP)
                  part_adv(IP)%DTRIM = 0.d0
                  
                  DO I = 1,4
                     ! Little check that we actually stay within the same cell.
                     SIGNED_DIST = U3D_GRID%CELL_FACES_COEFFS(1,I,IC)*part_adv(IP)%X &
                                 + U3D_GRID%CELL_FACES_COEFFS(2,I,IC)*part_adv(IP)%Y &
                                 + U3D_GRID%CELL_FACES_COEFFS(3,I,IC)*part_adv(IP)%Z &
                                 + U3D_GRID%CELL_FACES_COEFFS(4,I,IC)
                     IF (SIGNED_DIST > 1e-12) THEN
                        WRITE(*,*) 'Caution. Particle out! SIGNED_DIST = ', SIGNED_DIST
                        REMOVE_PART(IP) = .TRUE.
                     END IF
                  END DO

               END IF
            
            ELSE
               CALL ERROR_ABORT('Error! C-N mover only implemented for unstructured grids.')
            END IF
            
            ! IF (tID == 4 .AND. FINAL) THEN
            !    WRITE(66332,*) NCROSSINGS, NUMSTEPS
            ! END IF

         END DO ! WHILE (DTRIM .GT. 0.)

            ! _______ APPLY Z PERIODIC BCs ________

            ! Z we should be able to do this a posteriori (remember it could be more than one depth length out!)
         IF (BOOL_Z_PERIODIC) THEN
         
            DO WHILE (part_adv(IP)%Z .GT. ZMAX)
               part_adv(IP)%Z = ZMIN + (part_adv(IP)%Z - ZMAX)
            END DO
            DO WHILE (part_adv(IP)%Z .LT. ZMIN) 
               part_adv(IP)%Z = ZMAX + (part_adv(IP)%Z - ZMIN)
            END DO
      
         END IF 

         part_adv(IP)%DTRIM = DT ! For the next timestep.


         ! IF (COMPUTE_JACOBIAN) THEN

         !    DXDEBAR = DXDEBAR * SPECIES(part_adv(IP)%S_ID)%CHARGE*QE
         !    COUNTER = 0
         !    DO I = 1, U2D_GRID%NUM_CELLS
         !       IF (DXDEBAR(I) .NE. 0.d0) COUNTER = COUNTER + 1
         !    END DO
         !    IF (ALLOCATED(COLINDICES)) DEALLOCATE(COLINDICES)
         !    IF (ALLOCATED(DXDEBAR_NZ)) DEALLOCATE(DXDEBAR_NZ)
         !    ALLOCATE(COLINDICES(COUNTER))
         !    ALLOCATE(DXDEBAR_NZ(COUNTER))
         !    J = 1
         !    DO I = 1, U2D_GRID%NUM_CELLS
         !       IF (DXDEBAR(I) .NE. 0.d0) THEN
         !          COLINDICES(J) = I - 1
         !          DXDEBAR_NZ(J) = DXDEBAR(I)
         !          J = J + 1
         !       END IF
         !    END DO
         !    IF (COUNTER > 0) THEN
         !       CALL MatSetValues(dxde,1,IC-1,COUNTER,COLINDICES,DXDEBAR_NZ,ADD_VALUES,ierr)
         !    END IF
         !    ! Tutto qui. Il resto fuori dal loop particelle.
         ! END IF

      END DO ! End loop: DO IP = 1,NP_PROC

      !WRITE(*,*) 'Max number of steps on proc ', PROC_ID, ' = ', MAXNUMSTEPS

      ! ==============
      ! ========= Now remove part_adv that are out of the domain and reorder the array. 
      ! ========= Do this in the end of the advection step, since reordering the array 
      ! ========= mixes the part_adv.
      ! ==============
      IF (FINAL) THEN
         IP = NP_PROC
         DO WHILE (IP .GE. 1)

            ! Is particle IP out of the domain? Then remove it!
            IF (REMOVE_PART(IP)) THEN
               CALL REMOVE_PARTICLE_ARRAY(IP, part_adv, NP_PROC)
            ELSE IF (GRID_TYPE .NE. UNSTRUCTURED) THEN
               CALL CELL_FROM_POSITION(part_adv(IP)%X, part_adv(IP)%Y, IC)
               OLD_IC = part_adv(IP)%IC
               part_adv(IP)%IC = IC
               ! If cell-based particle weight has changed,
               IF (BOOL_RADIAL_WEIGHTING .AND. (IC .NE. OLD_IC)) THEN
                  WEIGHT_RATIO = CELL_FNUM(OLD_IC)/CELL_FNUM(IC)
                  ! If the weight has increased, the particle may be removed
                  IF (WEIGHT_RATIO .LT. 1.d0) THEN
                     rfp = rf()
                     IF (WEIGHT_RATIO .LT. rfp) CALL REMOVE_PARTICLE_ARRAY(IP, part_adv, NP_PROC)
                  ELSE IF (WEIGHT_RATIO .GT. 1.d0) THEN
                  ! If the weight has decreased, more part_adv may be added
                     rfp = rf()
                     DO WHILE ((WEIGHT_RATIO - 1.) .GT. rfp)
                        CALL INIT_PARTICLE(part_adv(IP)%X, part_adv(IP)%Y, part_adv(IP)%Z, &
                        part_adv(IP)%VX, part_adv(IP)%VY,part_adv(IP)%VZ, &
                        part_adv(IP)%EROT,part_adv(IP)%EVIB,part_adv(IP)%S_ID,IC,DT,NEWparticle)
                        CALL ADD_PARTICLE_ARRAY(NEWparticle, NP_PROC, part_adv)
                        WEIGHT_RATIO = WEIGHT_RATIO - 1.
                     END DO
                  END IF
               END IF
            END IF

            IP = IP - 1

         END DO
      END IF
      DEALLOCATE(REMOVE_PART)


      IF (FINAL) THEN
         ! Tally surface collisions from all processes
         CALL MPI_REDUCE(LOCAL_BOUNDARY_COLL_COUNT, BOUNDARY_COLL_COUNT, 4*N_SPECIES, MPI_INTEGER, MPI_SUM, 0, &
         MPI_COMM_WORLD, ierr)

         CALL MPI_REDUCE(LOCAL_WALL_COLL_COUNT, WALL_COLL_COUNT, N_WALLS*N_SPECIES, MPI_INTEGER, MPI_SUM, 0, &
         MPI_COMM_WORLD, ierr)
      END IF

      DEALLOCATE(LOCAL_BOUNDARY_COLL_COUNT)
      DEALLOCATE(LOCAL_WALL_COLL_COUNT)

      ! IF (tID == 4 .AND. FINAL) THEN
      !    CLOSE(66332)
      ! END IF
      
      !CALL VecDestroy(dxdexvals,ierr)
      !CALL VecDestroy(dxdeyvals,ierr)
      !CALL VecDestroy(dydexvals,ierr)
      !CALL VecDestroy(dydeyvals,ierr)
      !CALL VecDestroy(vals,ierr)
      !CALL VecDestroy(cols,ierr)

      IF (DUMP_PART_BOUND_START .GE. 0) THEN
         IF ((tID .GT. DUMP_PART_BOUND_START) .AND. (tID .NE. RESTART_TIMESTEP)) THEN
            IF (MOD(tID-DUMP_PART_BOUND_START, DUMP_PART_BOUND_EVERY) .EQ. 0) THEN
               CALL DUMP_BOUNDARY_PARTICLES_FILE(tID)
               IF (ALLOCATED(part_dump)) DEALLOCATE(part_dump)
               NP_DUMP_PROC = 0
            END IF
         END IF
      END IF


   END SUBROUTINE ADVECT_CN_B




   SUBROUTINE MOVE_PARTICLE_CN_B(part_adv, IP, E, B, MAGB, TIME)

      ! Moves particle with index IP for time TIME.
      ! For now simply rectilinear movement, will have to include Lorentz's force

      IMPLICIT NONE

      INTEGER, INTENT(IN)      :: IP
      REAL(KIND=8), DIMENSION(3), INTENT(IN) :: E, B
      REAL(KIND=8), INTENT(IN) :: TIME, MAGB
      REAL(KIND=8), DIMENSION(3) :: DIRB, VOLD, VNEW, VHALF, AMOVER, VMOVER
      REAL(KIND=8) :: QOM, NORMB, A
      TYPE(PARTICLE_DATA_STRUCTURE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: part_adv



      QOM = SPECIES(part_adv(IP)%S_ID)%CHARGE*QE/SPECIES(part_adv(IP)%S_ID)%MOLECULAR_MASS
      NORMB = NORM2(B)
      IF (NORMB == 0) THEN
         DIRB = [1,0,0]
      ELSE
         DIRB = B/NORMB
      END IF
      VOLD = [part_adv(IP)%VX, part_adv(IP)%VY, part_adv(IP)%VZ]

      IF (NORMB == 0) THEN
         AMOVER = QOM*E
         VMOVER = VOLD
      ELSE
         AMOVER = (1-MAGB)*QOM*(E+CROSS(VOLD,B)) + MAGB*QOM*DOT(E,DIRB)*DIRB
         VMOVER = (1-MAGB)*VOLD + MAGB*(CROSS(E,B)/(NORMB*NORMB) + DOT(VOLD,DIRB)*DIRB)
      END IF

      VHALF = VMOVER + 0.5*AMOVER*TIME
      
      part_adv(IP)%X = part_adv(IP)%X + VHALF(1)*TIME
      part_adv(IP)%Y = part_adv(IP)%Y + VHALF(2)*TIME
      part_adv(IP)%Z = part_adv(IP)%Z + VHALF(3)*TIME

      
      !VNEW = VOLD + QOM*(E + CROSS(VHALF,B)) * TIME
      VNEW = 2.*VHALF - VOLD

      part_adv(IP)%VX = VNEW(1)
      part_adv(IP)%VY = VNEW(2)
      part_adv(IP)%VZ = VNEW(3)

   END SUBROUTINE MOVE_PARTICLE_CN_B

   SUBROUTINE ASSIGN_CONDUCTIVE_PHI

      IMPLICIT NONE

      INTEGER :: I, J
      INTEGER :: VMN


      DO I=0, NNODES-1
         IF (IS_CONDUCTIVE(I)) THEN 
            IF (CONDUCTOR_NODEMAP(I) /= I) PHI_FIELD(I+1) = PHI_FIELD(CONDUCTOR_NODEMAP(I)+1) + CONDUCTOR_BIASMAP(I)
         END IF
      END DO
   END SUBROUTINE ASSIGN_CONDUCTIVE_PHI


END MODULE fields

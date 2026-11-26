/*
 * Assignment 2 - MPI 3D Stencil with Halo Exchange and Isovalue Counting
 *
 * Logic:
 * - 3D domain split across px*py*pz processes, each owning nx*ny*nz chunk
 * - F fields (variables), T time steps
 * - Count isovalue crossings per field per step, reduce to root
 *
 * Optimizations:
 * - Non-blocking communication overlapped with interior computation
 * - DOUBLE BUFFERING to avoid in-place update conflicts
 * - BUG FIX: Corrected interior loop bounds
 * - ZERO-COPY: Used MPI_Type_indexed to eliminate manual packing/unpacking
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define IDX(x, y, z, NX, NY) ((x) + (NX)*((y) + (NY)*(z)))

int main(int argc, char *argv[])
{
    MPI_Init(&argc, &argv);

    int myrank, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    if (argc < 13) {
        if (myrank == 0)
            fprintf(stderr, "Usage: %s d ppn px py pz nx ny nz T seed F isovalue\n", argv[0]);
        MPI_Finalize();
        return 1;
    }

    int d        = atoi(argv[1]);
    int ppn      = atoi(argv[2]);
    int px       = atoi(argv[3]);
    int py       = atoi(argv[4]);
    int pz       = atoi(argv[5]);
    int nx       = atoi(argv[6]);
    int ny       = atoi(argv[7]);
    int nz       = atoi(argv[8]);
    int T        = atoi(argv[9]);
    int seed     = atoi(argv[10]);
    int F        = atoi(argv[11]);
    double isovalue = atof(argv[12]);

    int h = (d - 1) / 6;

    int rx = myrank % px;
    int ry = (myrank / px) % py;
    int rz = myrank / (px * py);

    int nbr_xm = (rx > 0)    ? myrank - 1      : MPI_PROC_NULL;
    int nbr_xp = (rx < px-1) ? myrank + 1      : MPI_PROC_NULL;
    int nbr_ym = (ry > 0)    ? myrank - px     : MPI_PROC_NULL;
    int nbr_yp = (ry < py-1) ? myrank + px     : MPI_PROC_NULL;
    int nbr_zm = (rz > 0)    ? myrank - px*py  : MPI_PROC_NULL;
    int nbr_zp = (rz < pz-1) ? myrank + px*py  : MPI_PROC_NULL;

    int ex = nx + 2*h;
    int ey = ny + 2*h;
    int ez = nz + 2*h;
    long arrSize  = (long)nx * ny * nz;
    long extSize  = (long)ex * ey * ez;

    double **cur = (double **)malloc(F * sizeof(double *));
    double **nxt = (double **)malloc(F * sizeof(double *));
    for (int i = 0; i < F; i++) {
        cur[i] = (double *)calloc(extSize, sizeof(double));
        nxt[i] = (double *)calloc(extSize, sizeof(double));
    }

    srand(seed);
    for (int fi = 0; fi < F; fi++) {
        for (long j = 0; j < arrSize; j++) {
            int lx = (int)(j % nx);
            int ly = (int)((j / nx) % ny);
            int lz = (int)(j / ((long)nx * ny));
            long idx = IDX(lx + h, ly + h, lz + h, ex, ey);
            cur[fi][idx] = (double)rand() * (myrank + 1) / (110426.0 + fi + j);
        }
    }

    /* ==================================================================
     * NEW: Create MPI Derived Datatypes using MPI_Type_indexed
     * ================================================================== */
    MPI_Datatype type_x_face, type_y_face, type_z_face;
    int idx, z, y;

    /* --- X-Face: thickness 'h', height 'ny', depth 'nz' --- */
    int num_blocks_x = ny * nz;
    int *blens_x = (int *)malloc(num_blocks_x * sizeof(int));
    int *disps_x = (int *)malloc(num_blocks_x * sizeof(int));
    idx = 0;
    for (z = 0; z < nz; z++) {
        for (y = 0; y < ny; y++) {
            blens_x[idx] = h;
            disps_x[idx] = y * ex + z * ex * ey; /* Offset in units of double */
            idx++;
        }
    }
    MPI_Type_indexed(num_blocks_x, blens_x, disps_x, MPI_DOUBLE, &type_x_face);
    MPI_Type_commit(&type_x_face);
    free(blens_x); free(disps_x);

    /* --- Y-Face: width 'nx', thickness 'h', depth 'nz' --- */
    int num_blocks_y = h * nz;
    int *blens_y = (int *)malloc(num_blocks_y * sizeof(int));
    int *disps_y = (int *)malloc(num_blocks_y * sizeof(int));
    idx = 0;
    for (z = 0; z < nz; z++) {
        for (y = 0; y < h; y++) {
            blens_y[idx] = nx;
            disps_y[idx] = y * ex + z * ex * ey;
            idx++;
        }
    }
    MPI_Type_indexed(num_blocks_y, blens_y, disps_y, MPI_DOUBLE, &type_y_face);
    MPI_Type_commit(&type_y_face);
    free(blens_y); free(disps_y);

    /* --- Z-Face: width 'nx', height 'ny', thickness 'h' --- */
    int num_blocks_z = ny * h;
    int *blens_z = (int *)malloc(num_blocks_z * sizeof(int));
    int *disps_z = (int *)malloc(num_blocks_z * sizeof(int));
    idx = 0;
    for (z = 0; z < h; z++) {
        for (y = 0; y < ny; y++) {
            blens_z[idx] = nx;
            disps_z[idx] = y * ex + z * ex * ey;
            idx++;
        }
    }
    MPI_Type_indexed(num_blocks_z, blens_z, disps_z, MPI_DOUBLE, &type_z_face);
    MPI_Type_commit(&type_z_face);
    free(blens_z); free(disps_z);
    /* ================================================================== */

    long *local_count  = (long *)calloc(F, sizeof(long));
    long *global_count = (long *)calloc(F, sizeof(long));

    int TAG_XM=10, TAG_XP=11, TAG_YM=12, TAG_YP=13, TAG_ZM=14, TAG_ZP=15;

    MPI_Request *reqs = (MPI_Request *)malloc(12 * F * sizeof(MPI_Request));
    MPI_Status  *stats = (MPI_Status *)malloc(12 * F * sizeof(MPI_Status));

    MPI_Barrier(MPI_COMM_WORLD);
    double t_start = MPI_Wtime();

    /* ==================================================================
     * MAIN TIME LOOP
     * ================================================================== */
    for (int t = 0; t < T; t++) {

        int req_count = 0;

        /* --------------------------------------------------------------
         * 7a. Post ZERO-COPY non-blocking receives and sends
         * ------------------------------------------------------------ */
        for (int fi = 0; fi < F; fi++) {
            double *A = cur[fi];

            /* Post Receives directly into ghost layers */
            MPI_Irecv(&A[IDX(0, h, h, ex, ey)], 1, type_x_face, nbr_xm, TAG_XP, MPI_COMM_WORLD, &reqs[req_count++]);
            MPI_Irecv(&A[IDX(nx+h, h, h, ex, ey)], 1, type_x_face, nbr_xp, TAG_XM, MPI_COMM_WORLD, &reqs[req_count++]);
            
            MPI_Irecv(&A[IDX(h, 0, h, ex, ey)], 1, type_y_face, nbr_ym, TAG_YP, MPI_COMM_WORLD, &reqs[req_count++]);
            MPI_Irecv(&A[IDX(h, ny+h, h, ex, ey)], 1, type_y_face, nbr_yp, TAG_YM, MPI_COMM_WORLD, &reqs[req_count++]);
            
            MPI_Irecv(&A[IDX(h, h, 0, ex, ey)], 1, type_z_face, nbr_zm, TAG_ZP, MPI_COMM_WORLD, &reqs[req_count++]);
            MPI_Irecv(&A[IDX(h, h, nz+h, ex, ey)], 1, type_z_face, nbr_zp, TAG_ZM, MPI_COMM_WORLD, &reqs[req_count++]);

            /* Post Sends directly from inner boundary layers */
            MPI_Isend(&A[IDX(h, h, h, ex, ey)], 1, type_x_face, nbr_xm, TAG_XM, MPI_COMM_WORLD, &reqs[req_count++]);
            MPI_Isend(&A[IDX(nx, h, h, ex, ey)], 1, type_x_face, nbr_xp, TAG_XP, MPI_COMM_WORLD, &reqs[req_count++]);
            
            MPI_Isend(&A[IDX(h, h, h, ex, ey)], 1, type_y_face, nbr_ym, TAG_YM, MPI_COMM_WORLD, &reqs[req_count++]);
            MPI_Isend(&A[IDX(h, ny, h, ex, ey)], 1, type_y_face, nbr_yp, TAG_YP, MPI_COMM_WORLD, &reqs[req_count++]);
            
            MPI_Isend(&A[IDX(h, h, h, ex, ey)], 1, type_z_face, nbr_zm, TAG_ZM, MPI_COMM_WORLD, &reqs[req_count++]);
            MPI_Isend(&A[IDX(h, h, nz, ex, ey)], 1, type_z_face, nbr_zp, TAG_ZP, MPI_COMM_WORLD, &reqs[req_count++]);
        }

        /* --------------------------------------------------------------
         * 7b. Compute INTERIOR points while communication is in progress
         * ------------------------------------------------------------ */
        for (int fi = 0; fi < F; fi++) {
            double *A = cur[fi];
            double *B = nxt[fi];

            for (int lz = h; lz < nz - h; lz++) {           
                for (int ly = h; ly < ny - h; ly++) {
                    for (int lx = h; lx < nx - h; lx++) {
                        int gx = rx*nx + lx; 
                        int gy = ry*ny + ly;
                        int gz = rz*nz + lz;
                        int gnx = px*nx, gny = py*ny, gnz = pz*nz;

                        double sum = A[IDX(lx+h, ly+h, lz+h, ex, ey)];
                        int cnt = 1;

                        for (int s = 1; s <= h; s++) {
                            if (gx - s >= 0) { sum += A[IDX(lx+h-s, ly+h, lz+h, ex, ey)]; cnt++; }
                            if (gx + s < gnx){ sum += A[IDX(lx+h+s, ly+h, lz+h, ex, ey)]; cnt++; }
                        }
                        for (int s = 1; s <= h; s++) {
                            if (gy - s >= 0) { sum += A[IDX(lx+h, ly+h-s, lz+h, ex, ey)]; cnt++; }
                            if (gy + s < gny){ sum += A[IDX(lx+h, ly+h+s, lz+h, ex, ey)]; cnt++; }
                        }
                        for (int s = 1; s <= h; s++) {
                            if (gz - s >= 0) { sum += A[IDX(lx+h, ly+h, lz+h-s, ex, ey)]; cnt++; }
                            if (gz + s < gnz){ sum += A[IDX(lx+h, ly+h, lz+h+s, ex, ey)]; cnt++; }
                        }

                        B[IDX(lx+h, ly+h, lz+h, ex, ey)] = sum / cnt;
                    }
                }
            }
        }

        /* --------------------------------------------------------------
         * 7c. Wait for all background communication to finish
         * ------------------------------------------------------------ */
        MPI_Waitall(req_count, reqs, stats);

        /* --------------------------------------------------------------
         * 7d. Compute BOUNDARY points (those needing halo data)
         * ------------------------------------------------------------ */
        for (int fi = 0; fi < F; fi++) {
            double *A = cur[fi];
            double *B = nxt[fi];

            for (int lz = 0; lz < nz; lz++) {
                for (int ly = 0; ly < ny; ly++) {
                    for (int lx = 0; lx < nx; lx++) {

                        if (lx >= h && lx < nx-h &&
                            ly >= h && ly < ny-h &&
                            lz >= h && lz < nz-h)
                            continue; 

                        int gx = rx*nx + lx;
                        int gy = ry*ny + ly;
                        int gz = rz*nz + lz;
                        int gnx = px*nx, gny = py*ny, gnz = pz*nz;

                        double sum = A[IDX(lx+h, ly+h, lz+h, ex, ey)];
                        int cnt = 1;

                        for (int s = 1; s <= h; s++) {
                            if (gx - s >= 0) { sum += A[IDX(lx+h-s, ly+h, lz+h, ex, ey)]; cnt++; }
                            if (gx + s < gnx){ sum += A[IDX(lx+h+s, ly+h, lz+h, ex, ey)]; cnt++; }
                        }
                        for (int s = 1; s <= h; s++) {
                            if (gy - s >= 0) { sum += A[IDX(lx+h, ly+h-s, lz+h, ex, ey)]; cnt++; }
                            if (gy + s < gny){ sum += A[IDX(lx+h, ly+h+s, lz+h, ex, ey)]; cnt++; }
                        }
                        for (int s = 1; s <= h; s++) {
                            if (gz - s >= 0) { sum += A[IDX(lx+h, ly+h, lz+h-s, ex, ey)]; cnt++; }
                            if (gz + s < gnz){ sum += A[IDX(lx+h, ly+h, lz+h+s, ex, ey)]; cnt++; }
                        }

                        B[IDX(lx+h, ly+h, lz+h, ex, ey)] = sum / cnt;
                    }
                }
            }
        }

        /* --------------------------------------------------------------
         * 7e. Swap cur and nxt pointers 
         * ------------------------------------------------------------ */
        double **tmp = cur;
        cur = nxt;
        nxt = tmp;

        /* --------------------------------------------------------------
         * 7f. Count isovalue crossings 
         * ------------------------------------------------------------ */
        for (int fi = 0; fi < F; fi++) local_count[fi] = 0;

        for (int fi = 0; fi < F; fi++) {
            double *A = cur[fi];
            long cnt = 0;

            for (int lz = 0; lz < nz; lz++) {
                for (int ly = 0; ly < ny; ly++) {
                    for (int lx = 0; lx < nx; lx++) {
                        int gx = rx*nx + lx;
                        int gy = ry*ny + ly;
                        int gz = rz*nz + lz;
                        int gnx = px*nx, gny = py*ny, gnz = pz*nz;

                        double v0 = A[IDX(lx+h, ly+h, lz+h, ex, ey)];
                        double d0 = v0 - isovalue;

                        if (gx + 1 < gnx) {
                            double v1 = A[IDX(lx+h+1, ly+h, lz+h, ex, ey)];
                            if (d0 * (v1 - isovalue) < 0.0) cnt++;
                        }
                        if (gy + 1 < gny) {
                            double v1 = A[IDX(lx+h, ly+h+1, lz+h, ex, ey)];
                            if (d0 * (v1 - isovalue) < 0.0) cnt++;
                        }
                        if (gz + 1 < gnz) {
                            double v1 = A[IDX(lx+h, ly+h, lz+h+1, ex, ey)];
                            if (d0 * (v1 - isovalue) < 0.0) cnt++;
                        }
                    }
                }
            }
            local_count[fi] = cnt;
        }

        /* --------------------------------------------------------------
         * 7g. Reduce isovalue counts to root
         * ------------------------------------------------------------ */
        MPI_Reduce(local_count, global_count, F, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

        if (myrank == 0) {
            for (int fi = 0; fi < F; fi++) {
                printf("%ld", global_count[fi]);
                if (fi < F-1) printf(" ");
            }
            printf("\n");
        }

    } /* end time loop */

    MPI_Barrier(MPI_COMM_WORLD);
    double t_end = MPI_Wtime();
    if (myrank == 0) {
        printf("%f\n", t_end - t_start);
    }

    /* ------------------------------------------------------------------
     * 8. Cleanup Types and Memory
     * ------------------------------------------------------------------ */
    MPI_Type_free(&type_x_face);
    MPI_Type_free(&type_y_face);
    MPI_Type_free(&type_z_face);

    for (int i = 0; i < F; i++) { free(cur[i]); free(nxt[i]); }
    free(cur); free(nxt);
    free(reqs); free(stats);
    free(local_count); free(global_count);

    MPI_Finalize();
    return 0;
}
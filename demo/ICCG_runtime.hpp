#ifndef ICCG_FINAL_H
#define ICCG_FINAL_H

#include <Group.h>
#include <StatSpMat.h>
#include <Utils.h>
#include <executor.h>
#include <hdagg.h>
#include <lbc.h>
#include <sparse_inspector.h>
#include <LevelSchedule.hpp>
#include <sparse_utilities.h>
#include <SpMP_Interface.h>
#include <synk/barrier.hpp>

#include <algorithm>
#include <cmath>
#include <list>
#include <mkl.h>
#include <numeric>
#include <vector>

#include "BCSCMatrix.h"
#include "BLAS.h"
#include "FusionDemo.h"
#include "SuperNodalTools.h"
#include "sparse_blas_lib.h"
#include "MarcoUtils.hpp"

#ifndef DELETE_SAFE
#define DELETE_SAFE(x)   \
    {                    \
        if (x)           \
        {                \
            delete x;    \
            x = nullptr; \
        }                \
    }
#endif

using sym_lib::csc_to_csr, sym_lib::csr_to_csc, sym_lib::make_full, sym_lib::Convert_LBCCSR_to_SpMP;

namespace Scheduler
{
    inline double sparse_dot_product(int l1, int u1, int l2, int u2, const int *indices, const double *data)
    {
        double result = 0.0;
        while (l1 < u1 && l2 < u2)
        {
            if (indices[l1] == indices[l2]) // matching column?
                result += data[l1++] * data[l2++];
            else if (indices[l1] < indices[l2]) // else proceed until we find matching columns
                l1++;
            else
                l2++;
        }
        return result;
    }

    class SchedulerHDagg
    {
    protected:
        const CSR *csrA; // the original matrix
        CSC *cscA;       // the dependency DAG
        bool isSymmetric;
        bool isSerial = false;
        int nthreads;

        int n_, nnz_; // rows and nnz of lower triangular matrix

        CSR *csrALower;
        CSC *cscALower;

        timing_measurement schedulingTime;
        int ngroups;
        std::vector<int> final_level_ptr, final_part_ptr, final_node_ptr;
        int final_level_no;
        std::vector<int> DAG_ptr;
        std::vector<int> DAG_set;
        std::vector<int> group_set, group_ptr;
        std::vector<int> level_ptr, level_set;
        std::vector<int> group_DAG_ptr, group_DAG_set;
        int nlevels;
        double avg_par, max_diff, var;
        int part_no = 0;
        std::vector<double> cost;
        bool isLfactor;
        bool bin_pack;
        SpMP::LevelSchedule *p2pScheduleWithTransitiveReduction;
        const int *invPerm;
        bool isfirst_time;

        // int *diagptr; // csrA diagPtr;

        // double *lu;

    public:
        /*
         * @brief Class constructor
         * @param L Sparse Matrix with CSR format
         * @param L_csc Sparse Matrix with CSC format
         * @param correct_x The right answer for x
         * @param name The name of the algorithm
         * @param nt number of threads
         */
        SchedulerHDagg(const CSR *csrA, bool isSymmetric, int nthreads)
        {
            this->csrA = csrA;
            this->isSymmetric = isSymmetric;
            this->nthreads = nthreads;
            this->isfirst_time = true;

            // construct lower triangular matrix
            int lowerNnz = 0;
            const int *rowptr = csrA->p;
            const int *colidx = csrA->i;
            const double *val = csrA->x;
            int n = csrA->n;

            int *diagptr = new int[n];
            // ensure that the diagonal element is existed
            for (int i = 0; i < n; i++)
            {
                // diagptr[i] = rowptr[i + 1] - 1;
                for (int j = rowptr[i]; j < rowptr[i + 1]; j++)
                {
                    if (colidx[j] >= i)
                    {
                        diagptr[i] = j;
                        lowerNnz += diagptr[i] - rowptr[i] + 1;
                        break;
                    }
                }
            }
            csrALower = new CSR(n, n, lowerNnz);
            this->n_ = n;
            this->nnz_ = lowerNnz;
            int *lowerRowPtr = csrALower->p;
            int *lowerColIdx = csrALower->i;
            double *lowerVal = csrALower->x;
            lowerRowPtr[0] = 0;
            for (int i = 0; i < n; i++) // contain diagonal element
            {
                lowerRowPtr[i + 1] = lowerRowPtr[i] + diagptr[i] - rowptr[i] + 1;
                std::copy(colidx + rowptr[i], colidx + diagptr[i] + 1, lowerColIdx + lowerRowPtr[i]);
                std::copy(val + rowptr[i], val + diagptr[i] + 1, lowerVal + lowerRowPtr[i]);
            }
            printf("copy lower part end !\n");

            cscALower = csr_to_csc(csrALower);

            // this->lu = new double[lowerNnz];

            delete diagptr;
        }

        void computeCharacteristics(double &first, double &second, double &third,
                                    double &avg)
        {

            std::vector<double> max_array(final_level_no, 0);
            std::vector<double> whole_array(final_level_no, 0);
            for (int lvl = 0; lvl < final_level_no; lvl++)
            {
                double total_nodes = 0;
                double max_size = 0;
                for (int w_ptr = final_level_ptr[lvl]; w_ptr < final_level_ptr[lvl + 1];
                     ++w_ptr)
                {
                    int cc_size = final_part_ptr[w_ptr + 1] - final_part_ptr[w_ptr];
                    if (cc_size > max_size)
                    {
                        max_size = cc_size;
                    }
                    total_nodes += cc_size;
                }
                if (lvl == 0)
                {
                    first = max_size / total_nodes;
                }
                if (lvl == 1)
                {
                    second = max_size / total_nodes;
                }
                if (lvl == 2)
                {
                    third = max_size / total_nodes;
                }
                max_array[lvl] = max_size;
                whole_array[lvl] = total_nodes;
            }

            double max_cc_sizes = 0;
            for (auto &iter : max_array)
            {
                max_cc_sizes += iter;
            }
            avg = max_cc_sizes / n_;
        }

        void computeStatistic()
        {
            double part_no = 0;
            for (int i = 0; i < final_part_ptr.size() - 1; i++)
            {
                if (final_part_ptr[i + 1] != final_part_ptr[i])
                {
                    part_no++;
                }
            }
            this->part_no = part_no;
            avg_par = part_no / final_level_no;
            std::vector<double> max_part(final_level_no, 0);
            std::vector<double> min_part(final_level_no, 0);
            std::vector<double> level_weight(final_level_no, 0);
            for (int lvl = 0; lvl < final_level_no; lvl++)
            {
                double total_nodes = 0;
                double max_size = 0;
                double min_size = n_;
                for (int w_ptr = final_level_ptr[lvl]; w_ptr < final_level_ptr[lvl + 1];
                     ++w_ptr)
                {
                    double cc_size = final_part_ptr[w_ptr + 1] - final_part_ptr[w_ptr];
                    double cc_cost = 0;
                    for (int i = final_part_ptr[w_ptr]; i < final_part_ptr[w_ptr + 1];
                         i++)
                    {
                        int node = final_node_ptr[i];
                        cc_cost += cost[node];
                    }
                    cc_size = cc_cost;
                    if (cc_size > max_size)
                    {
                        max_size = cc_size;
                    }
                    if (cc_size < min_size)
                    {
                        min_size = cc_size;
                    }
                    total_nodes += cc_size;
                }
                max_part[lvl] = max_size;
                min_part[lvl] = min_size;
                level_weight[lvl] = total_nodes;
            }

            max_diff = 0;
            double total_weight = 0;
            for (int l = 0; l < final_level_no; l++)
            {
                max_diff += level_weight[l] * (max_part[l] - min_part[l]);
                total_weight += level_weight[l];
            }
            max_diff = max_diff / total_weight;
            var = 0;
        }
        double getSchedulingTime() { return schedulingTime.elapsed_time; }
        void getStatistic(double &avg_par, double &max_diff, double &var)
        {
            avg_par = this->avg_par;
            max_diff = this->max_diff;
            var = this->var;
        }
        void getWaveStatistic(int &nlevels, int &part_no)
        {
            part_no = this->part_no;
            nlevels = this->final_level_no;
        }
        ~SchedulerHDagg()
        {
            DELETE_SAFE(this->cscALower);
            DELETE_SAFE(this->csrALower);
            // DELETE_SAFE(this->lu);
            // DELETE_SAFE(this->diagptr);
        }

        void preprocessing();
        void runIC0(const CSR *mat, double *lu, const int *diagptr);
        void runForwardTRSV(const CSR *L, double *x, const double *b);
        void runBackwardTRSV(const CSR *U, double *x, const double *b);
    };

    void SchedulerHDagg::preprocessing()
    {
        schedulingTime.start_timer();
        if (isLfactor)
        {
            std::cout << "Building Tree" << std::endl;
            HDAGG::buildETree(csrALower, nnz_, DAG_ptr, DAG_set);
        }
        else
        {
            //                computingDAG_CSR(L1_csr_, DAG_ptr_not_prune,
            //                DAG_set_not_prune);
            HDAGG::partialSparsification(n_, nnz_, cscALower->p, cscALower->i, DAG_ptr,
                                         DAG_set);
        }

        HDAGG::treeBasedGroupingBFS(n_, DAG_ptr, DAG_set, ngroups, group_ptr, group_set, isLfactor);

        HDAGG::buildGroupDAG(n_, ngroups, group_ptr.data(), group_set.data(),
                             DAG_ptr.data(), DAG_set.data(), group_DAG_ptr,
                             group_DAG_set);

        // Computing node Cost
        cost.resize(ngroups, 0);
        auto CSC_Lp = cscALower->p;
        auto CSC_Li = cscALower->i;
        auto CSR_Lp = csrALower->p;
        auto CSR_Li = csrALower->i;
        HDAGG::costComputation(ngroups, CSC_Lp, CSC_Li, CSR_Lp, CSR_Li,
                               HDAGG::SpICh0_UL, group_ptr.data(), group_set.data(),
                               true, cost);

        HDAGG::HDAGG(ngroups, group_DAG_ptr[ngroups], group_DAG_ptr, group_DAG_set,
                     cost, nthreads, final_level_no, final_level_ptr,
                     final_part_ptr, final_node_ptr, false, false, bin_pack);

        HDAGG::ungroupingScheduleAndApplyOrdering(
            n_, final_level_no, final_level_ptr, final_part_ptr, final_node_ptr,
            group_ptr, group_set, DAG_ptr.data(), DAG_set.data(), true, false);

        // // Create Group set
        HDAGG::getFinalScheduleDAG(n_, final_level_no, final_level_ptr.data(),
                                   final_part_ptr.data(), final_node_ptr.data(),
                                   cscALower->p, cscALower->i, ngroups, group_ptr,
                                   group_set, DAG_ptr, DAG_set);
        if (!isfirst_time)
        {
            delete p2pScheduleWithTransitiveReduction;
        }

        // Create DAG
        CSC *CSC_DAG =
            new CSC(DAG_ptr.size() - 1, DAG_ptr.size() - 1, DAG_set.size());
        std::copy(DAG_ptr.begin(), DAG_ptr.end(), CSC_DAG->p);
        std::copy(DAG_set.begin(), DAG_set.end(), CSC_DAG->i);
        std::fill(CSC_DAG->x, CSC_DAG->x + DAG_set.size(), 1);
        CSC_DAG->stype = -1;
        auto tmp = make_full(CSC_DAG);
        auto CSR_A = csc_to_csr(tmp);
        delete tmp;
        delete CSC_DAG;
        // Create SpMP schedule
        // Convert lbc CSR version to SpMP CSR version
        auto *A = new SpMP::CSR();
        Convert_LBCCSR_to_SpMP(CSR_A, A);

        // /////////////////////////////////////////////////////////////////////////////
        // // Construct schedules
        // /////////////////////////////////////////////////////////////////////////////
        bool hasZeroDiag = A->hasZeroDiag();
        if (hasZeroDiag)
        {
            fprintf(stderr, "Matrix has a zero diagonal element. Can't do Gauss Seidel\n");
        }

        int *symRowPtr = NULL, *symColIdx = NULL, *symDiagPtr = NULL,
            *symExtPtr = NULL;
        bool wasSymmetric = getSymmetricNnzPattern(A, &symRowPtr, &symDiagPtr,
                                                   &symExtPtr, &symColIdx);

        p2pScheduleWithTransitiveReduction = new SpMP::LevelSchedule;
        if (wasSymmetric)
        {
            p2pScheduleWithTransitiveReduction->constructTaskGraph(*A);
        }
        else
        {
            p2pScheduleWithTransitiveReduction->constructTaskGraph(
                A->m, symRowPtr, symDiagPtr, symExtPtr, symColIdx,
                SpMP::PrefixSumCostFunction(symRowPtr));

            FREE(symRowPtr);
            FREE(symColIdx);
            FREE(symDiagPtr);
            FREE(symExtPtr);
        }

        // /////////////////////////////////////////////////////////////////////////////
        // // Reorder matrix
        // /////////////////////////////////////////////////////////////////////////////
        const int *perm = p2pScheduleWithTransitiveReduction->origToThreadContPerm;
        const int *invPerm =
            p2pScheduleWithTransitiveReduction->threadContToOrigPerm;
        assert(SpMP::isPerm(perm, A->m));
        assert(SpMP::isPerm(invPerm, A->m));
        this->invPerm = invPerm;

        delete A;
        delete CSR_A;
        isfirst_time = false;

        // std::copy(csrALower->x, csrALower->x + csrALower->nnz, lu);

        schedulingTime.measure_elapsed_time();
    }
    /**
     * for full matrix
     */
    void SchedulerHDagg::runIC0(const CSR *mat, double *lu, const int *diagptr)
    {
        // std::copy(mat->x, mat->x + mat->nnz, lu);
        timing_measurement t1;
        auto Lp = mat->p;
        auto Li = mat->i;
        auto Lx = mat->x;
        const SpMP::LevelSchedule &schedule = *p2pScheduleWithTransitiveReduction;
        const int *perm = invPerm;
        t1.start_timer();
#pragma omp parallel
        {
            int nthreads = omp_get_num_threads();
            int tid = omp_get_thread_num();

            const int ntasks = schedule.ntasks;
            const short *nparents = schedule.nparentsForward;
            const std::vector<int> &threadBoundaries = schedule.threadBoundaries;
            const std::vector<int> &taskBoundaries = schedule.taskBoundaries;

            int nPerThread = (ntasks + nthreads - 1) / nthreads;
            int nBegin = std::min(nPerThread * tid, ntasks);
            int nEnd = std::min(nBegin + nPerThread, ntasks);

            volatile int *taskFinished = schedule.taskFinished;
            int **parents = schedule.parentsForward;

            memset((char *)(taskFinished + nBegin), 0, (nEnd - nBegin) * sizeof(int));

            synk::Barrier::getInstance()->wait(tid);

            for (int task = threadBoundaries[tid]; task < threadBoundaries[tid + 1];
                 ++task)
            {
                SPMP_LEVEL_SCHEDULE_WAIT;

                for (int c = taskBoundaries[task]; c < taskBoundaries[task + 1]; ++c)
                {
                    int group = perm[c];
                    for (int g_ptr = group_ptr[group]; g_ptr < group_ptr[group + 1];
                         g_ptr++)
                    {
                        int i = group_set[g_ptr];
                        for (int k = Lp[i]; k < diagptr[i]; k++)
                        {
                            //   x[i] -= Lx[j] * x[Li[j]];
                            int j = Li[k];
                            double dp = sparse_dot_product(
                                Lp[i], diagptr[i],
                                Lp[j], diagptr[j],
                                Li, lu);
                            const double L_ij = lu[k];
                            const double L_jj = lu[diagptr[i]];
                            lu[k] = (L_ij - dp) / L_jj;
                        }
                        // x[i] /= Lx[Lp[i + 1] - 1];
                        double dv = sparse_dot_product(
                            Lp[i], diagptr[i],
                            Lp[i], diagptr[i],
                            Li, lu);
                        const double L_ii = lu[diagptr[i]];
                        if (L_ii - dv >= 0)
                        {
                            lu[diagptr[i]] = std::sqrt(L_ii - dv);
                        }
                    }
                }
                SPMP_LEVEL_SCHEDULE_NOTIFY;
            } // for each task
        } // omp parallel
        t1.measure_elapsed_time();
        // sym_lib::copy_vector(0, n_, x_in_, x_);
        // return t1;
    }
    void SchedulerHDagg::runForwardTRSV(const CSR *L, double *x, const double *b)
    {
        timing_measurement t1;
        auto Lp = L->p;
        auto Li = L->i;
        auto Lx = L->x;
        const SpMP::LevelSchedule &schedule = *p2pScheduleWithTransitiveReduction;
        const int *perm = invPerm;
        // double *x = x_in_;
        t1.start_timer();
#pragma omp parallel
        {
            int nthreads = omp_get_num_threads();
            int tid = omp_get_thread_num();

            const int ntasks = schedule.ntasks;
            const short *nparents = schedule.nparentsForward;
            const std::vector<int> &threadBoundaries = schedule.threadBoundaries;
            const std::vector<int> &taskBoundaries = schedule.taskBoundaries;

            int nPerThread = (ntasks + nthreads - 1) / nthreads;
            int nBegin = std::min(nPerThread * tid, ntasks);
            int nEnd = std::min(nBegin + nPerThread, ntasks);

            volatile int *taskFinished = schedule.taskFinished;
            int **parents = schedule.parentsForward;

            memset((char *)(taskFinished + nBegin), 0, (nEnd - nBegin) * sizeof(int));

            synk::Barrier::getInstance()->wait(tid);

            for (int task = threadBoundaries[tid]; task < threadBoundaries[tid + 1];
                 ++task)
            {
                SPMP_LEVEL_SCHEDULE_WAIT;

                for (int c = taskBoundaries[task]; c < taskBoundaries[task + 1]; ++c)
                {
                    int group = perm[c];
                    for (int g_ptr = group_ptr[group]; g_ptr < group_ptr[group + 1];
                         g_ptr++)
                    {
                        int i = group_set[g_ptr];
                        double sum = 0.0;
                        for (int j = Lp[i]; j < Lp[i + 1] - 1; j++)
                        {
                            sum += Lx[j] * x[Li[j]];
                        }
                        x[i] = (b[i] - sum) / Lx[Lp[i + 1] - 1];
                    }
                }
                SPMP_LEVEL_SCHEDULE_NOTIFY;
            } // for each task
        } // omp parallel
        t1.measure_elapsed_time();
        // sym_lib::copy_vector(0, n_, x_in_, x_);
        // return t1;
    }
    void SchedulerHDagg::runBackwardTRSV(const CSR *U, double *x, const double *b)
    {
        timing_measurement t1;
        auto Lp = U->p;
        auto Li = U->i;
        auto Lx = U->x;
        const SpMP::LevelSchedule &schedule = *p2pScheduleWithTransitiveReduction;
        const int *perm = invPerm;
        // double *x = x_in_;
        t1.start_timer();
#pragma omp parallel
        {
            int nthreads = omp_get_num_threads();
            int tid = omp_get_thread_num();

            const int ntasks = schedule.ntasks;
            const short *nparents = schedule.nparentsBackward;
            const std::vector<int> &threadBoundaries = schedule.threadBoundaries;
            const std::vector<int> &taskBoundaries = schedule.taskBoundaries;

            int nPerThread = (ntasks + nthreads - 1) / nthreads;
            int nBegin = std::min(nPerThread * tid, ntasks);
            int nEnd = std::min(nBegin + nPerThread, ntasks);

            volatile int *taskFinished = schedule.taskFinished;
            int **parents = schedule.parentsBackward;

            memset((char *)(taskFinished + nBegin), 0, (nEnd - nBegin) * sizeof(int));

            synk::Barrier::getInstance()->wait(tid);

            for (int task = threadBoundaries[tid + 1] - 1; task >= threadBoundaries[tid];
                 --task)
            {
                SPMP_LEVEL_SCHEDULE_WAIT;

                for (int c = taskBoundaries[task + 1] - 1; c >= taskBoundaries[task]; --c)
                {
                    int group = perm[c];
                    for (int g_ptr = group_ptr[group + 1] - 1; g_ptr >= group_ptr[group];
                         --g_ptr)
                    {
                        int i = group_set[g_ptr];
                        double sum = 0.0;
                        for (int j = Lp[i + 1] - 1; j > Lp[i]; j--)
                        {
                            sum += Lx[j] * x[Li[j]];
                        }
                        x[i] = (b[i] - sum) / Lx[Lp[i]];
                    }
                }
                SPMP_LEVEL_SCHEDULE_NOTIFY;
            } // for each task
        } // omp parallel
        t1.measure_elapsed_time();
        // sym_lib::copy_vector(0, n_, x_in_, x_);
        // return t1;
    }

} // namespace ScheduleHDagg

#endif
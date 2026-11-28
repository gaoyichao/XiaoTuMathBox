#ifndef XTMB_NUMERICAL_LINEAR_SYSTEM
#define XTMB_NUMERICAL_LINEAR_SYSTEM

#include <XiaoTuMathBox/LinearAlgibra/LinearAlgibra.hpp>

namespace xiaotu {


    template <typename Scalar>
    class LinearSystem
    {
        public:
            template <typename XMat, typename AMat, typename BMat,
                      bool XIsMatrix = XMat::IsMatrix,
                      bool AIsMatrix = AMat::IsMatrix,
                      bool BIsMatrix = BMat::IsMatrix>
            LinearSystem(XMat const & x0, AMat const & A, BMat const & B)
                : _x(x0), _A(A), _B(B)
            {
                assert(_x.Cols() == 1);
                assert(_x.Rows() == _A.Cols() && _A.Cols() == _A.Rows());
                assert(_B.Rows() == _x.Rows());
            }

            /**
             * @brief 微分方程 dx = Ax + Bu
             * 
             * @param [in] x 初始状态
             * @param [in] pu 控制量指针, nullptr 表示没有控制量
             */
            template <typename XMat, typename UMat,
                      bool XIsMatrix = XMat::IsMatrix,
                      bool UIsMatrix = UMat::IsMatrix>
            DMatrix<Scalar> DotX(XMat const & x,
                                 UMat const * pu = nullptr) const
            {
                DMatrix<Scalar> re = _A * x;
                if (nullptr != pu) {
                    assert(pu->Rows() == _B.Cols());
                    re += _B * (*pu);
                }
                return re;
            }

            /**
             * @brief 按照欧拉法推进一个步长 dt
             * 
             * @param [in] dt 仿真步长
             * @param [in] pu 控制量指针, nullptr 表示没有控制量
             */
            template <typename UMat, bool UIsMatrix = UMat::IsMatrix>
            DMatrix<Scalar> EulerStep(Scalar dt, UMat const * pu = nullptr)
            {
                auto dx = DotX(_x, pu);
                return _x + dx * dt;
            }

            /**
             * @brief 按照中点法（二阶龙格-库塔）推进一个步长 dt
             * 
             * @param [in] dt 仿真步长
             * @param [in] pu 控制量指针, nullptr 表示没有控制量（假设步长内 u 恒定）
             */
            template <typename UMat = DMatrix<Scalar>, bool UIsMatrix = UMat::IsMatrix>
            DMatrix<Scalar> MidpointStep(Scalar dt, UMat const * pu = nullptr)
            {
                Scalar half_dt = dt * static_cast<Scalar>(0.5);

                DMatrix<Scalar> k1 = DotX(_x, pu);
                DMatrix<Scalar> x_mid = _x + k1 * half_dt;

                DMatrix<Scalar> k2 = DotX(x_mid, pu);
                return _x + k2 * dt;
            }

            /**
             * @brief 按照经典四阶龙格-库塔法（RK4）推进一个步长 dt
             * 
             * @param [in] dt 仿真步长
             * @param [in] pu 控制量指针, nullptr 表示没有控制量（假设步长内 u 恒定）
             */
            template <typename UMat = DMatrix<Scalar>, bool UIsMatrix = UMat::IsMatrix>
            DMatrix<Scalar> RK4Step(Scalar dt, UMat const * pu = nullptr) const
            {
                Scalar half_dt = dt * static_cast<Scalar>(0.5);

                DMatrix<Scalar> k1 = DotX(_x, pu);
                DMatrix<Scalar> k2 = DotX(_x + k1 * half_dt, pu);
                DMatrix<Scalar> k3 = DotX(_x + k2 * half_dt, pu);
                DMatrix<Scalar> k4 = DotX(_x + k3 * dt, pu);

                // 5. 按 1:2:2:1 加权平均推进
                return _x + (k1 + k2 * static_cast<Scalar>(2.0)
                                + k3 * static_cast<Scalar>(2.0)
                                + k4) * dt / static_cast<Scalar>(6.0);
            }

            /**
             * @brief 更新系统状态
             */
            template <typename XMat, bool XIsMatrix = XMat::IsMatrix>
            LinearSystem & UpdateState(XMat const & x)
            {
                assert(x.Cols() == _x.Cols() && x.Rows() == _x.Rows());
                _x = x;
                return *this;
            }

            /**
             * @brief 当前系统状态
             */
            DMatrix<Scalar> const & State() const
            {
                return _x;
            }

        private:
            DMatrix<Scalar> _x;
            DMatrix<Scalar> _A;
            DMatrix<Scalar> _B;

    };

}

#endif


#ifndef MOONOLITH_MATLAB_SCRIPTER_HPP
#define MOONOLITH_MATLAB_SCRIPTER_HPP

#include <sstream>
#include <fstream>

#include "moonolith_vector.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_line.hpp"

namespace moonolith {

    class MatlabScripter {
    public:


        template<typename T, int Dim>
        void plot(const Line<T, Dim> &line, const std::string &modifier = "b-")
        {
            ss_ << "\n";

            ss_ << "plot";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";


            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";

                ss_ << line.p0[i] << " ";
                ss_ << line.p1[i] << " ";

                ss_ << "] ";
                
                if(i + 1 < Dim) {
                    ss_ << ",";
                }
            } 

            ss_ << ", \'" << modifier << "\'" << ");\n";
        }

        template<typename T, int Dim>
        void plot(const Polygon<T, Dim> &poly, const std::string &modifier = "b-")
        {
            const auto &p = poly.points;
            const auto N = poly.size();

            ss_ << "\n";

            ss_ << "plot";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";


            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";
                for(std::size_t k = 0; k < N; ++k) {
                    ss_ << p[k][i] << " ";
                }

                ss_ << p[0][i] << "] ";
                if(i + 1 < Dim) {
                    ss_ << ",";
                }
            } 

            ss_ << ", \'" << modifier << "\'" << ");\n";
        }

        template<typename T, int Dim>
        void plot(const Vector<T, Dim> &p, const std::string &modifier = "b-")
        {
            ss_ << "plot";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";

            for(int i = 0; i < Dim; ++i) {
                ss_ << p[i] << ", ";
            }

            ss_ << " \'" << modifier << "\'" << ");\n";
        }

        template<typename T, int Dim>
        void text(const Vector<T, Dim> &p, const std::string &text)
        {
            ss_ << "text";

            ss_ << "(";

            for(int i = 0; i < Dim; ++i) {
                ss_ << p[i] << ", ";
            }

            ss_ << " \'" << text << "\'" << ");\n";
        }

        template<typename T, int Dim, std::size_t N>
        void plot(const std::array<Vector<T, Dim>, N> &p, const std::string &modifier = "b-")
        {
            ss_ << "\n";

            ss_ << "plot";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";


            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";
                for(std::size_t k = 0; k < N; ++k) {
                    ss_ << p[k][i] << " ";
                }

                ss_ <<  "]";

                if(i + 1 < Dim) {
                    ss_ << ",";
                }
            } 

            ss_ << ", \'" << modifier << "\'" << ");\n";
        }


        template<typename T, int Dim>
        void plot(const Storage<Vector<T, Dim>> &p, const std::string &modifier = "b-")
        {
            ss_ << "\n";

            ss_ << "plot";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";


            std::size_t N = p.size();
            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";
                for(std::size_t k = 0; k < N; ++k) {
                    ss_ << p[k][i] << " ";
                }

                ss_ <<  "]";

                if(i + 1 < Dim) {
                    ss_ << ",";
                }
            } 

            ss_ << ", \'" << modifier << "\'" << ");\n";
        }

        template<typename T, int Dim, std::size_t N>
        void plot_polygon(const std::array<Vector<T, Dim>, N> &p, const std::string &modifier = "b-")
        {
            ss_ << "\n";

            ss_ << "plot";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";


            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";
                for(std::size_t k = 0; k < N; ++k) {
                    ss_ << p[k][i] << " ";
                }

                ss_ << p[0][i] << "] ";
                if(i + 1 < Dim) {
                    ss_ << ",";
                }
            } 

            ss_ << ", \'" << modifier << "\'" << ");\n";

        }

        void close_all()
        {
            ss_ << "close all;\n";
        }

        void hold_on()
        {
            ss_ << "hold on;\n";
        }

        void axis_equal()
        {
            ss_ << "axis equal;\n";
        }

        template<typename T, int Dim, std::size_t N>
        void quiver(const std::array<Vector<T, Dim>, N> &p, const std::array<Vector<T, Dim>, N> &v, const T scale = 1.)
        {
            ss_ << "\n";
            ss_ << "quiver";

            if(Dim == 3) {
                ss_ << "3";
            }

            ss_ << "(";

            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";
                for(std::size_t k = 0; k < N; ++k) {
                    ss_ << p[k][i] << " ";
                }

                ss_ <<  "],";
            }

            for(int i = 0; i < Dim; ++i) {
                ss_ <<  "[ ";
                for(std::size_t k = 0; k < N; ++k) {
                    ss_ << v[k][i] << " ";
                }

                ss_ <<  "],";
            } 

            ss_ << scale << ");\n";
        }

        bool save(const std::string &path) const
        {
            std::ofstream os(path.c_str());
            if(!os.good()) {
                assert(false);
                return false;
            }

            os << ss_.str();
            return true;
        }

    private:
        std::stringstream ss_;
    };
}

#endif //MOONOLITH_MATLAB_SCRIPTER_HPP

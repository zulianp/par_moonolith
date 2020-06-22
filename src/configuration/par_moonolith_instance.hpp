#ifndef PAR_MOONOLITH_INSTANCE_HPP
#define PAR_MOONOLITH_INSTANCE_HPP

namespace moonolith {
    class Moonolith {
    public:
        static void Init(int argc, char *argv[]);
        static int Finalize();
        static void Abort();
    };
}  // namespace moonolith

#endif  // PAR_MOONOLITH_INSTANCE_HPP

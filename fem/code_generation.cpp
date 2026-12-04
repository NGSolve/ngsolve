#include "coefficient.hpp"
#include <algorithm>
#include <filesystem>
#include<l2hofe_impl.hpp>
#include<l2hofefo.hpp>
#include<regex>
#include<cstdio>
#include<cstdlib>
#include<core/mpi_wrapper.hpp>

#if defined __GNUC__ && !defined __EMSCRIPTEN__
#include <unistd.h>   // for mkdtemp
#endif

namespace ngfem
{
  bool code_uses_tensors = false;
  bool code_uses_equivalence_keys = false;

  filesystem::path CreateTempDir()
  {
      static int counter = 0;
      int rank = 0;
#ifdef PARALLEL
      if(MPI_Loaded())
        rank = ngcore::NgMPI_Comm(NG_MPI_COMM_WORLD).Rank();
#endif // PARALLEL
      filesystem::path dir;
#ifdef WIN32
      dir = filesystem::path(std::tmpnam(nullptr)).concat("_ngsolve_"+ToString(rank)+"_"+ToString(counter++));
#else // WIN32
      string tmp_template = filesystem::temp_directory_path().append("ngsolve_tmp_"+ToString(rank)+"_"+ToString(counter++)+"_XXXXXX");
      if(mkdtemp(&tmp_template[0])==nullptr)
          throw Exception("could not create temporary directory");
      dir = tmp_template;
#endif // WIN32
      filesystem::create_directories(dir);
      return dir;
  }
  
    atomic<unsigned> Code::id_counter{0};

    void Code::AddLinkFlag(string flag)
    {
        if(std::find(std::begin(link_flags), std::end(link_flags), flag) == std::end(link_flags))
          link_flags.push_back(flag);
    }

    string Code::AddPointer(const void *p, string name, string type, string qualifiers)
    {
        if(name == "")
          name = "compiled_code_pointer" + ToString(id_counter++);
        top += "extern \"C\" " + qualifiers + " " + type + " " + name + ";\n";
        stringstream s_ptr;
#ifdef WIN32
        s_ptr << "0x";
#endif
        s_ptr << std::hex << p;
        string value_expression = s_ptr.str();
        if(type.find('*') != string::npos)
          value_expression = "reinterpret_cast<" + type + ">(" + value_expression + ")";
        pointer += "[[maybe_unused]] " + qualifiers + " " + type + " " + name + " = " + value_expression + ";\n";
        return name;
    }

  void Code :: Declare (string type, int i, FlatArray<int> dims)
  {
    if (code_uses_tensors)
      {
        body += "Tens<" + type;
        for (int j = 0; j < dims.Size(); j++)
          body += ',' + ToLiteral(dims[j]);
        body += "> var_" + ToLiteral(i) + ";\n";
      }
    else
      {
        size_t prod=1;
        for (auto d : dims) prod *= d;
        for (int j = 0; j < prod; j ++)
          body += type + Var(" var", i, j, dims).S() + ";\n";
        
        /*
          body += type + " var_" + ToLiteral(i);
          for (int j = 0; j < dims.Size(); j++)
          body += '_' + ToLiteral(dims[j]);
          body += ";\n";
        */
      }
  }
  

  void Code :: Declare (int i, FlatArray<int> dims, bool iscomplex)
  {
    /*
    string type = iscomplex ? "Complex" : "double";
    if(is_simd) type = "SIMD<" + res_type + ">";
    if(deriv==1) type = "AutoDiff<1," + type + ">";
    if(deriv==2) type = "AutoDiffDiff<1," + type + ">";
    */
    string type = GetType (iscomplex);
    
    if (code_uses_tensors)
      {
        body += "Tens<" + type;
        for (int j = 0; j < dims.Size(); j++)
          body += ',' + ToLiteral(dims[j]);
        body += "> var_" + ToLiteral(i) + ";\n";
      }
    else
      {
        size_t prod=1;
        for (auto d : dims) prod *= d;
        for (int j = 0; j < prod; j ++)
          body += type + Var(" var", i, j, dims).S() + ";\n";
      }
  }


  string Code :: AssignNew (int i, int comp, FlatArray<int> dims, CodeExpr expr, bool iscomplex) const
  {
    if (!code_uses_tensors)
      return Var(i, comp, dims).Assign(expr);
    string res;
    if (comp == 0)
      {
        res = "Tens<" + GetType(iscomplex);
        for (auto d : dims)
          res += ',' + ToLiteral(d);
        res += "> var_" + ToLiteral(i) + ";\n";
      }
    return res + Var(i, comp, dims).Assign(expr, false);
  }

  string Code :: GetType (bool iscomplex) const
  {
    string type = iscomplex ? "Complex" : "double";
    if(is_simd) type = "SIMD<" + type + ">";
    if(deriv==1) type = "AutoDiff<1," + type + ">";
    if(deriv==2) type = "AutoDiffDiff<1," + type + ">";

    return type;
  }




    shared_ptr<SharedLibrary> CompileCode(const std::vector<std::variant<filesystem::path, string>> &codes, const std::vector<string> &link_flags, bool keep_files, optional<string> compiler, optional<string> linker)
    {
      static ngstd::Timer tcompile("CompiledCF::Compile");
      static ngstd::Timer tlink("CompiledCF::Link");
      static std::map<string, shared_ptr<SharedLibrary>> library_cache;
      static std::mutex cache_mutex;

      std::lock_guard<std::mutex> guard(cache_mutex);

      // check if code is already in compiler cache
      stringstream cache_key_stream;
      if(compiler) cache_key_stream << "# COMPILER: " << *compiler << endl;
      if(linker) cache_key_stream << "# LINKER: " << *linker << endl;
      for(auto & path_or_code : codes)
      {
        if(std::holds_alternative<filesystem::path>(path_or_code))
        {
            ifstream codefile(std::get<filesystem::path>(path_or_code));
            cache_key_stream << codefile.rdbuf() << endl;
        }
        else
            cache_key_stream << std::get<string>(path_or_code) << endl;
      }

      auto cache_key = cache_key_stream.str();

      auto it = library_cache.find(cache_key);
      if (it != library_cache.end())
          return it->second;

      string object_files;

      filesystem::path cwd = filesystem::absolute(".");
      filesystem::path lib_dir = CreateTempDir();
      string chdir_cmd = "cd " + lib_dir.string() + " && ";

      for(auto i : Range(codes.size())) {
        filesystem::path src_file;
        if(std::holds_alternative<filesystem::path>(codes[i]))
        {
            src_file = filesystem::absolute(std::get<filesystem::path>(codes[i]));
            if(src_file.string().find(filesystem::temp_directory_path().string()) == 0)
            {
              // src_file is a temporary file outside lib_dir, copy it and use it's name for compilation
              // to avoid ccache misses
              auto dest_file = filesystem::path(lib_dir) / src_file.filename();
              filesystem::copy_file(src_file, dest_file, filesystem::copy_options::overwrite_existing);
              src_file = dest_file.filename();
            }
        }
        else
        {
            string code = std::get<string>(codes[i]);
            src_file = filesystem::path(lib_dir).append("code_" + ToString(i) + ".cpp");
            ofstream codefile(src_file);
            codefile << code;
            codefile.close();
            src_file = src_file.filename();
        }
        cout << IM(3) << "compiling..." << endl;
        tcompile.Start();
#ifdef WIN32
        string compiler_cmd = compiler.value_or("ngscxx.bat");
        string scompile = "cmd /C \"ngscxx.bat " + src_file.string();
        object_files += " " + filesystem::path(src_file).replace_extension(".obj ").string();
#else // WIN32
        string compiler_cmd = compiler.value_or("ngscxx");
        auto obj_file = " " + filesystem::path(src_file).replace_extension(".o").string();
        string scompile = compiler_cmd + " -c " + src_file.string() + " -o " + obj_file;
        object_files += obj_file;
#endif // WIN32
        int err = system((chdir_cmd + scompile).c_str());
        if (err) throw Exception ("problem calling compiler, command: " + scompile);
        tcompile.Stop();
      }

      cout << IM(3) << "linking..." << endl;
      tlink.Start();
      auto lib_file = filesystem::path(lib_dir).append("library");
#ifdef WIN32
      string linker_cmd = linker.value_or("ngsld.bat");
      lib_file.concat(".dll");
      string slink = "cmd /C \"" + linker_cmd + " /OUT:" + lib_file.string() + " " + object_files;
      for (auto flag : link_flags)
        slink += " "+flag;
      slink += " \"";
#else // WIN32
      lib_file.concat(".so");
      string linker_cmd = linker.value_or("ngsld");
      string slink = linker_cmd + " -shared " + object_files + " -o " + lib_file.string();
      if(!linker)
        slink += " -lngstd -lngbla -lngfem -lngla -lngcomp -lngcore -lnanobind";
      for (auto flag : link_flags)
        slink += " "+flag;
#endif // WIN32
      int err = system((chdir_cmd + slink).c_str());
      if (err) throw Exception ("problem calling linker, command: " + slink);
      tlink.Stop();

      cout << IM(3) << "done" << endl;
      shared_ptr<SharedLibrary> lib;
      if(keep_files)
      {
          cout << IM(2) << "keeping generated files at " << lib_dir.string() << endl;
          lib = make_shared<SharedLibrary>(lib_file);
      }
      else
          lib = make_shared<SharedLibrary>(lib_file, lib_dir);
      library_cache[cache_key] = lib;
      return lib;
    }

    namespace detail {
        // T_CalcShape is protected, thus we have to derive
        template <ELEMENT_TYPE ET, typename BASE>
          class MyFEL : public BASE {
            public:
              using BASE::ndof;
              using BASE::vnums;
              using BASE::order;
              using BASE::order_inner;
              using BASE::GetFaceSort;
              using BASE::GetEdgeSort;
              MyFEL(int order) : BASE(order) {}
              MyFEL() : BASE() {}
              template<typename Tx, typename TFA>
                INLINE void MyCalcShape (TIP<ET_trait<ET>::DIM,Tx> ip, TFA & shape) const
                {
                    BASE::T_CalcShape(ip, shape);
                }
              void GetDiagMassMatrix(FlatVector<> mass) const {
                  throw Exception("GetDiagMassMatrix not implemented");
              }
          };

        // This class behaves like a numeric type, but 'records' all computations in expression strings
        struct CCode {
            static std::vector<string> expressions;
            static int find( std::vector<string> &v, string val ){
                int i = 0;
                for(auto &s : v) {
                    if(s==val)
                        return i;
                    i++;
                }
                return -1;
            }

            static string strip(string s) {
                int n = s.size();
                if(n<=1) return s;
                if(s[0] == '(' && s[n-1] == ')') return strip(s.substr(1,n-2));
                return s;
            }
            mutable string s;

            static CCode Par(const CCode &c) {
                return c.s;
            }

            void Check() {
                static string int_num = "var[0-9]*";
                static regex pattern(int_num);
                if(s=="") return;
                int index = find( expressions, strip(s));
                if(index>=0) {
                    s = "var"+ToString(index);
                }
                else {
                    if(!regex_match(strip(s), pattern)) {
                        expressions.push_back(strip(s));
                        s = "var"+ToString(expressions.size()-1);
                    }
                }
            }

            CCode() : s("") { } 
          
            CCode(const CCode &c) :
              s(c.s)
            {
                Check();
            }

            CCode(string as) : s(as) {
                Check();
            }

            CCode(double val) {
                std::stringstream str;
                str << fixed << setprecision( 15 ) << val;
                s = str.str();
                Check();
            }

            virtual CCode operator +(const CCode &c) { return CCode(s+'+'+c.s); }
            virtual CCode operator -(const CCode &c) { return CCode(s+'-'+c.s); }
            virtual CCode operator -() { return CCode('-'+s); }
            virtual CCode operator *(const CCode &c) { return CCode(s+'*'+c.s); }
            virtual void operator +=(const CCode &c) { *this = *this+c; }
            virtual void operator *=(const CCode &c) { *this = *this*c; }
            virtual CCode &operator=(const CCode &c) {
                s = c.s;
                return *this;
            }
            virtual CCode operator /(const CCode &c) { return CCode(s+'/'+c.s); }
        };

        std::vector<string> CCode::expressions;
        CCode operator -(int val, const CCode &c) { return CCode(1.0*val)-c; }
        CCode operator *(int val, const CCode &c) { return CCode(1.0*val)*c; }
        CCode operator -(double val, const CCode &c) { return CCode(val)-c; }
        CCode operator *(double val, const CCode &c) { return CCode(val)*c; }
        // GLSL float version of ngcore::ClampPyramidApex
        CCode ClampPyramidApex (const CCode &z) { return CCode("min("+z.s+",0.999999)"); }

        ostream &operator <<(ostream & s, const CCode &c) {
            s << c.s;
            return s;
        }

        // Generate code for L2HighOrder elements
        string GenerateL2ElementCode(int order) {
            auto genCode = [&] (const auto &fel, auto ip, string elname) -> string
            {
                stringstream f;
                f <<
                  "float Eval" << elname << "(int element, float x, float y, float z )\n"
                  "{                             \n"
                  " float result = 0.0;" << endl;

                stringstream ss;
                fel.MyCalcShape (ip, SBLambda([&] (int i, auto c) {
                                              ss << "result += texelFetch( coefficients, element*"+ToString(fel.ndof) + "+"  + ToString(i) + ").r * " + c.s << ";" << endl;
                                              }));

                int i = 0;
                for(auto &s : CCode::expressions)
                    f << "float var" << ToString(i++) << " = " <<  s << ";" << endl;
                f << ss.str() << endl;
                f << "return result;" << endl;
                f << "}" << endl;
                return f.str();
            };

            string code;
            {
              CCode::expressions.clear(); CCode x("x"); CCode y("y"); TIP<2,CCode> ip(x,y, -1, VOL);
                code += genCode(MyFEL<ET_TRIG, L2HighOrderFE<ET_TRIG>>(order), ip, "TRIG");
            } {
              CCode::expressions.clear(); CCode x("x"); CCode y("y"); TIP<2,CCode> ip(x,y, -1, VOL);
                code += genCode(MyFEL<ET_QUAD, L2HighOrderFE<ET_QUAD>>(order), ip, "QUAD");
            } {
              CCode::expressions.clear(); CCode x("x"); CCode y("y"); CCode z("z"); TIP<3,CCode> ip(x,y,z, -1, VOL);
                code += genCode(MyFEL<ET_TET, L2HighOrderFE<ET_TET>>(order), ip, "TET");
            } {
              CCode::expressions.clear(); CCode x("x"); CCode y("y"); CCode z("z"); TIP<3,CCode> ip(x,y,z, -1, VOL);
                code += genCode(MyFEL<ET_HEX, L2HighOrderFE<ET_HEX>>(order), ip, "HEX");
            } {
              CCode::expressions.clear(); CCode x("x"); CCode y("y"); CCode z("z"); TIP<3,CCode> ip(x,y,z, -1, VOL);
                code += genCode(MyFEL<ET_PYRAMID, L2HighOrderFE<ET_PYRAMID>>(order), ip, "PYRAMID");
            } {
              CCode::expressions.clear(); CCode x("x"); CCode y("y"); CCode z("z"); TIP<3,CCode> ip(x,y,z, -1, VOL);
                code += genCode(MyFEL<ET_PRISM, L2HighOrderFE<ET_PRISM>>(order), ip, "PRISM");
            }
            return code;
        }

    }
}

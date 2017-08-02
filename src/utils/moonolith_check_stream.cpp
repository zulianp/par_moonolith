#include "moonolith_check_stream.hpp"
#include "moonolith_input_stream.hpp"
#include "moonolith_output_stream.hpp"

#include <iostream>
#include <string>

namespace moonolith {

	inline static bool read_string_with_max_length(
		const Integer max_length, 
		std::string &str, 
		InputStream &is)
	{
		Integer n;
		is >> n;
		if(n > max_length) {
			return false;
		}

		str.resize(n);
		is.read(&str[0], n);
		return true;
	}

	inline static bool write_string(
		const std::string &str, 
		OutputStream &os)
	{
		os << Integer(str.size());
		os.write(&str[0], str.size());
		return true;
	}

	void CheckStream::read(const std::string &expected, 
						   InputStream &is, 
						   const std::string &file, 
						   const int line)
	{
		std::string actual;

		if(!is.good()) {
			std::cerr << "[Error] expected " << expected << " but stream is not good. At " << file << ":" << line << "\n";
		}

		if(!read_string_with_max_length(expected.size(), actual, is)) {
			std::cerr << "[Error] expected " << expected << " length differs. At " << file << ":" << line << "\n";
			assert(false);
		}

		if(expected != actual) {
			std::cerr << "[Error] expected " << expected << " read " << actual << " instead. At " << file << ":" << line << "\n";
			assert(false);
		}
	}


	void CheckStream::write(
		const std::string &str, 
		OutputStream &os)
	{
		write_string(str, os);
	}
}

#ifndef MOONOLITH_FORWARD_DECLARATIONS_HPP
#define MOONOLITH_FORWARD_DECLARATIONS_HPP

#define MOONOLITH_DEBUG(_Expr) _Expr

namespace moonolith {
	typedef unsigned char byte;
	
	class Serializable;
	class Stream;
	class InputStream;
	class OutputStream;
	class ByteInputStream;
	class ByteOutputStream;
	class DebugInputStream;
	class DebuOutputStream;
} /* moonolith */
	
#endif // MOONOLITH_FORWARD_DECLARATIONS_HPP

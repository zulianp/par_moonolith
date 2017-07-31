#ifndef CUTLIBPP_TRAVERSAL_LISTENER_H
#define CUTLIBPP_TRAVERSAL_LISTENER_H 

#include "cutlibpp_RemoteNode.hpp"

namespace cutlibpp {
	template<class Tree>
	class TraversalListener {
	public:
		typedef typename Tree::Node Node;
		typedef cutlibpp::RemoteNode<Node> RemoteNode;

		virtual ~TraversalListener() {}
		virtual void entryAdded(Tree &tree, Node &node, const RemoteNode &remoteNode, const SizeType remoteRank) = 0;
		virtual void traversalTerminated() = 0;
	};
}


#endif //CUTLIBPP_TRAVERSAL_LISTENER_H



# XML files are read with EzXML.jl. Elements are matched by their local names: the XML files of
# EGI MFF recordings use default namespaces, which plain XPath names do not match.

# root element of an XML file; malformed files: ArgumentError
function _xml_root(file_name::String)::EzXML.Node
    doc = try
        EzXML.readxml(file_name)
    catch err
        err isa EzXML.XMLError || rethrow()
        throw(ArgumentError("$file_name is not a valid XML file: $(strip(err.message))."))
    end
    return EzXML.root(doc)
end

# child elements called `name`
_xml_children(node::EzXML.Node, name::String)::Vector{EzXML.Node} =
    EzXML.Node[n for n in EzXML.eachelement(node) if EzXML.nodename(n) == name]

# first child element called `name` (`nothing` if absent)
function _xml_child(node::EzXML.Node, name::String)::Union{Nothing, EzXML.Node}
    for n in EzXML.eachelement(node)
        EzXML.nodename(n) == name && return n
    end
    return nothing
end

# no namespace prefixes in XPath expressions (EzXML warns about default namespaces)
const _XML_NO_NS = Pair{String, String}[]

# all descendant elements called `name`, in document order
_xml_find(node::EzXML.Node, name::String)::Vector{EzXML.Node} =
    findall("descendant::*[local-name()='$name']", node, _XML_NO_NS)

# text of the first child element called `name`
function _xml_text(node::EzXML.Node, name::String, default::String = "")::String
    n = _xml_child(node, name)
    return isnothing(n) ? default : String(strip(EzXML.nodecontent(n)))
end

# value of an attribute (`nothing` if absent)
_xml_attr(node::EzXML.Node, name::String)::Union{Nothing, String} =
    haskey(node, name) ? node[name] : nothing

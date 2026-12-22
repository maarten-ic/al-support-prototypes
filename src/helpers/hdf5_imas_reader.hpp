// Header-only C++ vibe port of h5py_imas_reader.py.
//
// Reads IMAS data directly from the HDF5 files of an IMAS database entry
// (master.h5 and friends), without using the IMAS access layer.
//
// Requires the HDF5 C library (<hdf5.h>). Define nothing; just include this file
// and link against HDF5.
//
// Example:
//   hdf5_imas_reader::Hdf5DBEntry entry("/path/to/imas/entry");
//   auto wall = entry.get("wall");
//   auto grid_ggd = wall.field("description_ggd")[0].field("grid_ggd")[0];
//   std::vector<hsize_t> shape;
//   auto geometry = grid_ggd.field("space")[0].field("objects_per_dimension")[0]
//                       .field("object")[0].field("geometry")
//                       .value<double>(&shape);

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <variant>
#include <vector>

#include <hdf5.h>

namespace hdf5_imas_reader {

namespace detail {

// RAII owner of an HDF5 identifier. Closes it with the matching close function.
class Handle {
public:
    using CloseFn = herr_t (*)(hid_t);

    Handle(hid_t id, CloseFn close, const std::string& what) : id_(id), close_(close)
    {
        if (id_ < 0) throw std::runtime_error("HDF5 failed to open " + what);
    }
    ~Handle()
    {
        if (id_ >= 0) close_(id_);
    }
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;

    hid_t get() const { return id_; }

private:
    hid_t id_;
    CloseFn close_;
};

// Map a C++ element type to the matching HDF5 native memory type.
template <typename T>
hid_t native_type()
{
    if constexpr (std::is_same_v<T, std::int8_t>) return H5T_NATIVE_INT8;
    else if constexpr (std::is_same_v<T, std::uint8_t>) return H5T_NATIVE_UINT8;
    else if constexpr (std::is_same_v<T, std::int16_t>) return H5T_NATIVE_INT16;
    else if constexpr (std::is_same_v<T, std::uint16_t>) return H5T_NATIVE_UINT16;
    else if constexpr (std::is_same_v<T, std::int32_t>) return H5T_NATIVE_INT32;
    else if constexpr (std::is_same_v<T, std::uint32_t>) return H5T_NATIVE_UINT32;
    else if constexpr (std::is_same_v<T, std::int64_t>) return H5T_NATIVE_INT64;
    else if constexpr (std::is_same_v<T, std::uint64_t>) return H5T_NATIVE_UINT64;
    else if constexpr (std::is_same_v<T, float>) return H5T_NATIVE_FLOAT;
    else if constexpr (std::is_same_v<T, double>) return H5T_NATIVE_DOUBLE;
    else static_assert(!sizeof(T*), "hdf5_imas_reader: unsupported element type");
}

} // namespace detail

// A slice with step 1, like Python's slice(start, stop). A missing stop means "to the end".
struct Slice {
    std::int64_t start = 0;
    std::optional<std::int64_t> stop;
};

// One index per selected dimension: an integer (drops the dimension) or a slice (keeps it).
using Index = std::variant<std::int64_t, Slice>;

// Hyperslab selection on a dataset with the given dimensions.
struct Selection {
    std::vector<hsize_t> start;
    std::vector<hsize_t> count;
    std::vector<hsize_t> out_shape;  // dimensions of the result (integer indices removed)
};

inline Selection make_selection(const std::vector<hsize_t>& dims, const std::vector<Index>& indices)
{
    if (indices.size() > dims.size())
        throw std::out_of_range("hdf5_imas_reader: too many indices for dataset");

    Selection sel;
    for (std::size_t d = 0; d < dims.size(); ++d) {
        const auto n = static_cast<std::int64_t>(dims[d]);
        const Index* idx = d < indices.size() ? &indices[d] : nullptr;

        if (idx == nullptr) {
            sel.start.push_back(0);
            sel.count.push_back(dims[d]);
            sel.out_shape.push_back(dims[d]);
        } else if (const auto* i = std::get_if<std::int64_t>(idx)) {
            const std::int64_t v = *i < 0 ? *i + n : *i;
            if (v < 0 || v >= n) throw std::out_of_range("hdf5_imas_reader: index out of range");
            sel.start.push_back(static_cast<hsize_t>(v));
            sel.count.push_back(1);  // integer index: dimension dropped from out_shape
        } else {
            const auto& s = std::get<Slice>(*idx);
            auto norm = [n](std::int64_t x) { return std::clamp<std::int64_t>(x < 0 ? x + n : x, 0, n); };
            const std::int64_t b = norm(s.start);
            std::int64_t e = s.stop ? norm(*s.stop) : n;
            if (e < b) e = b;
            sel.start.push_back(static_cast<hsize_t>(b));
            sel.count.push_back(static_cast<hsize_t>(e - b));
            sel.out_shape.push_back(static_cast<hsize_t>(e - b));
        }
    }
    return sel;
}

class Hdf5IMASHelper {
public:
    Hdf5IMASHelper(std::shared_ptr<detail::Handle> file, std::shared_ptr<detail::Handle> group,
                   std::string path, std::vector<Index> indices)
        : file_(std::move(file)), group_(std::move(group)), path_(std::move(path)),
          indices_(std::move(indices))
    {
    }

    // Python: helper[int] or helper[slice]. Appends "[]" to the path and an index.
    Hdf5IMASHelper operator[](std::int64_t i) const { return with_index(Index{i}); }
    Hdf5IMASHelper operator[](const Slice& s) const { return with_index(Index{s}); }

    // Python: helper["name"]. Appends "&name" to the path.
    Hdf5IMASHelper operator[](const std::string& name) const
    {

        return Hdf5IMASHelper(file_, group_, path_.empty() ? name : path_ + "&" + name, indices_);
    }

    // Python: helper.name (attribute access). Same as operator[](name).
    Hdf5IMASHelper field(const std::string& name) const { return (*this)[name]; }

    // Python: shape. Returns the selected values of the *_SHAPE (or AOS_SHAPE) dataset.
    std::vector<std::int64_t> shape() const
    {
        const std::string aos = path_ + "[]&AOS_SHAPE";
        const bool is_aos = H5Lexists(group_->get(), aos.c_str(), H5P_DEFAULT) > 0;
        const std::string name = is_aos ? aos : path_ + "_SHAPE";
        const auto vals = read_at<std::int32_t>(name, indices_, nullptr);
        return {vals.begin(), vals.end()};
    }

    // Python: len(helper), i.e. the size of the first dimension.
    std::size_t size() const
    {
        const auto s = shape();
        return s.empty() ? 0 : static_cast<std::size_t>(s[0]);
    }

    // Python: helper.value. Reads the selected data as a flat row-major vector.
    // If shape_out is given, it receives the dimensions of the result.
    template <typename T>
    std::vector<T> value(std::vector<hsize_t>* shape_out = nullptr) const
    {
        if (path_.empty()) throw std::logic_error("hdf5_imas_reader: no IDS field selected");
        return read_at<T>(path_, indices_, shape_out);
    }

    // Python: helper.value for a string field (variable-length UTF-8 in IMAS HDF5).
    // Returns the selected strings as a flat row-major vector.
    std::vector<std::string> strings(std::vector<hsize_t>* shape_out = nullptr) const
    {
        if (path_.empty()) throw std::logic_error("hdf5_imas_reader: no IDS field selected");
        const std::string& name = path_;

        detail::Handle dset(H5Dopen2(group_->get(), name.c_str(), H5P_DEFAULT), H5Dclose, name);
        detail::Handle fspace(H5Dget_space(dset.get()), H5Sclose, name + " dataspace");

        std::vector<hsize_t> dims(H5Sget_simple_extent_ndims(fspace.get()));
        H5Sget_simple_extent_dims(fspace.get(), dims.data(), nullptr);

        const Selection sel = make_selection(dims, indices_);
        if (H5Sselect_hyperslab(fspace.get(), H5S_SELECT_SET, sel.start.data(), nullptr,
                                sel.count.data(), nullptr) < 0)
            throw std::runtime_error("hdf5_imas_reader: invalid selection for " + name);

        detail::Handle mspace(H5Screate_simple(static_cast<int>(sel.count.size()),
                                               sel.count.data(), nullptr),
                              H5Sclose, "memory dataspace");

        // Variable-length string memory type; HDF5 allocates each string.
        detail::Handle memtype(H5Tcopy(H5T_C_S1), H5Tclose, "string type");
        if (H5Tset_size(memtype.get(), H5T_VARIABLE) < 0 ||
            H5Tset_cset(memtype.get(), H5T_CSET_UTF8) < 0)
            throw std::runtime_error("hdf5_imas_reader: cannot set string type for " + name);

        std::size_t n = 1;
        for (hsize_t c : sel.count) n *= static_cast<std::size_t>(c);

        std::vector<char*> buf(n, nullptr);
        if (n > 0 && H5Dread(dset.get(), memtype.get(), mspace.get(), fspace.get(), H5P_DEFAULT,
                             buf.data()) < 0)
            throw std::runtime_error("hdf5_imas_reader: HDF5 string read failed for " + name);

        std::vector<std::string> out;
        out.reserve(n);
        for (char* s : buf) out.emplace_back(s ? s : "");
        if (n > 0) H5Dvlen_reclaim(memtype.get(), mspace.get(), H5P_DEFAULT, buf.data());

        if (shape_out) *shape_out = sel.out_shape;
        return out;
    }

private:
    Hdf5IMASHelper with_index(Index idx) const
    {
        auto indices = indices_;
        indices.push_back(std::move(idx));
        return Hdf5IMASHelper(file_, group_, path_ + "[]", std::move(indices));
    }

    template <typename T>
    std::vector<T> read_at(const std::string& name, const std::vector<Index>& indices,
                           std::vector<hsize_t>* out_shape) const
    {
        detail::Handle dset(H5Dopen2(group_->get(), name.c_str(), H5P_DEFAULT), H5Dclose, name);
        detail::Handle fspace(H5Dget_space(dset.get()), H5Sclose, name + " dataspace");

        std::vector<hsize_t> dims(H5Sget_simple_extent_ndims(fspace.get()));
        H5Sget_simple_extent_dims(fspace.get(), dims.data(), nullptr);

        const Selection sel = make_selection(dims, indices);
        if (H5Sselect_hyperslab(fspace.get(), H5S_SELECT_SET, sel.start.data(), nullptr,
                                sel.count.data(), nullptr) < 0)
            throw std::runtime_error("hdf5_imas_reader: invalid selection for " + name);

        detail::Handle mspace(H5Screate_simple(static_cast<int>(sel.count.size()),
                                               sel.count.data(), nullptr),
                              H5Sclose, "memory dataspace");

        std::size_t n = 1;
        for (hsize_t c : sel.count) n *= static_cast<std::size_t>(c);

        std::vector<T> out(n);
        if (n > 0 && H5Dread(dset.get(), detail::native_type<T>(), mspace.get(), fspace.get(),
                             H5P_DEFAULT, out.data()) < 0)
            throw std::runtime_error("hdf5_imas_reader: HDF5 read failed for " + name);

        if (out_shape) *out_shape = sel.out_shape;
        return out;
    }

    std::shared_ptr<detail::Handle> file_;   // keeps the master file open
    std::shared_ptr<detail::Handle> group_;  // the IDS group (e.g. "wall")
    std::string path_;                        // HDF5 dataset name built so far
    std::vector<Index> indices_;              // indices applied to the final dataset
};

// An IMAS database entry directory containing master.h5 (read-only).
class Hdf5DBEntry {
public:
    explicit Hdf5DBEntry(const std::filesystem::path& imas_entry_path)
    {
        std::string s = imas_entry_path.string();
        constexpr std::string_view prefix = "imas:hdf5?path=";
        if (s.rfind(prefix, 0) == 0) s.erase(0, prefix.size());

        path_ = s;
        const std::filesystem::path masterfile = path_ / "master.h5";
        if (!std::filesystem::exists(masterfile))
            throw std::runtime_error("Invalid path for IMAS entry '" + path_.string() +
                                     "': no master.h5 found.");

        masterfile_ = std::make_shared<detail::Handle>(
            H5Fopen(masterfile.string().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose,
            masterfile.string());
    }

    // Python: entry.get(ids_name, occurrence). Opens the group "<ids_name>" or "<ids_name>_<occurrence>".
    Hdf5IMASHelper get(const std::string& ids_name, int occurrence = 0) const
    {
        const std::string groupname =
            occurrence ? ids_name + "_" + std::to_string(occurrence) : ids_name;
        if (H5Lexists(masterfile_->get(), groupname.c_str(), H5P_DEFAULT) <= 0)
            throw std::out_of_range("No group '" + groupname + "' in IMAS entry");

        auto group = std::make_shared<detail::Handle>(
            H5Gopen2(masterfile_->get(), groupname.c_str(), H5P_DEFAULT), H5Gclose, groupname);
        return Hdf5IMASHelper(masterfile_, std::move(group), "", {});
    }

    const std::filesystem::path& path() const { return path_; }

private:
    std::filesystem::path path_;
    std::shared_ptr<detail::Handle> masterfile_;
};

} // namespace hdf5_imas_reader

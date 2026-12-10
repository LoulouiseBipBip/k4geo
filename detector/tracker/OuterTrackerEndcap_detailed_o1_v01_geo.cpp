//====================================================================
//  Vertex Detector implementation for the FCC-ee IDEA detector
//--------------------------------------------------------------------
//
//Copy of  VertexEndcap_detailed_o1_v03 (A. Ilg) with two changes, used
// for the ALFA Outer Tracker endcap disks:
// - A 'stave' r is the position of the stave centre. In the previous version,
//   it was at rmin + (sensor width)/2 + r, which depends on the module width.
//   Now that we have modules of differnet width, the definition does not hold.
// - New <support> element, continuous disk support made of two half-disks,
//   separated by a gap (22.11.2026 gap value not fixed). Made stacked along z
//   carbon fiber, foam, fiber.
// - Components can be tubes along the string (cooling pipes), with the same
//   convention as VertexBarrel_detailed_o1_v03: no 'width', but
//   'inner_radius' / 'outer_radius'; their z extent is 2 * outer_radius.
//
//  Author     : A. Ilg
//
//  This code allows to build a tracker/vertex endcap made out of staves
//  as it is used in the IDEA vertex detector design by F. Palla and
//  F. Bosi as of mid-2023.
//  The staves are arranged in petals, and can feature any number of modules.
//  The modules can be built by smaller rectangular structures to represent
//  both sensitive and insensitive (periphery) parts so that e.g Quad
//  modules can be bult. When using this detector constructor, in addition,
//  the DD4hep_GenericSurfaceInstallerPlugin plugin needs to be instantiated
//  in the xml compact file to define the sensitive surfaces.
//====================================================================

#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/Printout.h"
#include "XML/Utilities.h"
#include "XMLHandlerDB.h"

#include <list>

using namespace std;

using dd4hep::_toString;
using dd4hep::Assembly;
using dd4hep::Box;
using dd4hep::BUILD_ENVELOPE;
using dd4hep::DEBUG;
using dd4hep::Detector;
using dd4hep::DetElement;
using dd4hep::getAttrOrDefault;
using dd4hep::INFO;
using dd4hep::Material;
using dd4hep::PlacedVolume;
using dd4hep::Position;
using dd4hep::Ref_t;
using dd4hep::RotationX;
using dd4hep::RotationZYX;
using dd4hep::SensitiveDetector;
using dd4hep::Transform3D;
using dd4hep::Translation3D;
using dd4hep::Tube;
using dd4hep::Volume;
using dd4hep::WARNING;
using dd4hep::ExtrudedPolygon;

static Ref_t create_detector(Detector& theDetector, xml_h e, SensitiveDetector sens) {
  xml_det_t x_det = e;
  string det_name = x_det.nameStr();
  bool reflect = x_det.reflect(false);
  DetElement sdet(det_name, x_det.id());
  PlacedVolume pv;

  // --- create an envelope volume and position it into the world ---------------------

  Volume envelope = dd4hep::xml::createPlacedEnvelope(theDetector, e, sdet);
  dd4hep::xml::setDetectorTypeFlag(e, sdet);

  if (theDetector.buildType() == BUILD_ENVELOPE)
    return sdet;

  envelope.setVisAttributes(theDetector, x_det.visStr());
  sens.setType("tracker");

  // Struct to support multiple readout or support layers (both using this struct)
  struct componentsStruct {
    string name;
    double z_offset;
    double offset;
    vector<double> thicknesses; // extent in z; 2 * outer radius for a tube
    vector<double> widths;
    vector<double> offsets;
    vector<double> z_offsets;
    vector<Material> materials;
    vector<string> viss;
    vector<bool> isTube; // true: cylinder along the string (e.g. cooling pipe), false: box
    vector<double> inner_radii;
    vector<double> outer_radii;
  };

  // Struct to support end-of-stave structures
  struct endOfStaveStruct {
    string name;
    double z_offset;
    double offset;
    double max_length;
    vector<double> thicknesses;
    vector<double> lengths;
    vector<double> offsets;
    vector<double> z_offsets;
    vector<double> dxs; // Distance of end-of-stave structure to stave itself
    vector<double> xs; // Indicating whether end of stave struct should be place on pos x side (if x>0) or on neg x side
                       // (if x<0). Didn't work with using nsides
    vector<Volume> volumes;
  };

  // --- Module information struct ---
  struct module_information {
    string name;

    vector<componentsStruct> components_vec;
    vector<endOfStaveStruct> endOfStaves;
    double sensor_offset;
    double sensor_thickness;
    double sensor_z_offset;
    vector<double> sensor_thicknesses;
    vector<double> insensitive_thicknesses_below;
    vector<double> insensitive_thicknesses_above;
    vector<bool> sensor_sensitives;
    vector<double> sensor_z_offsets;
    vector<double> sensor_xmin;
    vector<double> sensor_xmax;
    vector<double> sensor_ymin;
    vector<double> sensor_ymax;
    string sensor_name;
    vector<string> sensor_names;
    double sensor_width;
    double sensor_length;
    vector<Volume> sensor_volumes;
    Material sensor_material;
    int nSensitivePerModule = 0;
    int nGroupingModules;
  };
  list<module_information> module_information_list;

  // --- Collect module(s) information
  for (xml_coll_t mi(x_det, _U(module)); mi; ++mi) {
    xml_comp_t x_mod = mi;

    module_information m;
    m.name = x_mod.nameStr();

    // Components
    xml_coll_t c_components(x_mod, _U(components));
    for (c_components.reset(); c_components; ++c_components) {
      componentsStruct components;
      components.name = xml_comp_t(c_components).nameStr();
      components.z_offset = xml_comp_t(c_components).z_offset(0);
      components.offset = xml_comp_t(c_components).offset(0);
      xml_coll_t c_component(c_components, _U(component));
      for (c_component.reset(); c_component; ++c_component) {
        xml_comp_t component = c_component;
        // Same convention as VertexBarrel_detailed_o1_v03: a component with a width is a box, a component
        // without width but with inner_radius / outer_radius is a tube (cooling pipe or fluid) along the
        // string. For a tube, thickness = 2 * outer_radius and z_offset is where the tube's bounding box starts
        bool isTube = !component.hasAttr(_Unicode(width));
        double thickness = isTube ? 2. * component.outer_radius() : component.thickness();
        if (thickness == 0.)
          continue; // Skip components with zero thickness
        components.thicknesses.push_back(thickness);
        components.isTube.push_back(isTube);
        components.inner_radii.push_back(isTube ? component.inner_radius() : 0.);
        components.outer_radii.push_back(isTube ? component.outer_radius() : 0.);
        components.widths.push_back(isTube ? thickness : component.width());
        components.offsets.push_back(component.offset(0));
        components.z_offsets.push_back(component.z_offset(0));
        components.materials.push_back(theDetector.material(component.materialStr()));
        components.viss.push_back(component.visStr());
      }
      m.components_vec.push_back(components);
    }

    // End of stave structures
    xml_coll_t c_endOfStave(x_mod, _U(end_z));
    int iEndOfStave = 0;
    for (c_endOfStave.reset(); c_endOfStave; ++c_endOfStave, ++iEndOfStave) {
      endOfStaveStruct endOfStave;
      endOfStave.z_offset = xml_comp_t(c_endOfStave).z_offset(0);
      endOfStave.offset = xml_comp_t(c_endOfStave).offset(0);
      endOfStave.name = xml_comp_t(c_endOfStave).nameStr();
      vector<double> total_lengths;
      xml_coll_t c_component = xml_coll_t(c_endOfStave, _U(component));
      for (c_component.reset(); c_component; ++c_component) {
        xml_comp_t component = c_component;
        double thickness = component.thickness();
        if (thickness == 0.)
          continue; // Skip components with zero thickness
        endOfStave.thicknesses.push_back(thickness);
        endOfStave.lengths.push_back(component.length());
        endOfStave.offsets.push_back(component.offset(0));
        endOfStave.z_offsets.push_back(component.z_offset(0));
        endOfStave.dxs.push_back(component.dx());
        endOfStave.xs.push_back(component.x());
        total_lengths.push_back(component.length() + component.z_offset(0) + endOfStave.z_offset +
                                component.thickness());

        Box ele_box = Box(component.width() / 2., component.length() / 2., component.thickness() / 2.);
        Volume ele_vol = Volume(endOfStave.name + _toString(iEndOfStave, "_%d"), ele_box,
                                theDetector.material(component.materialStr()));
        ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.visStr());

        endOfStave.volumes.push_back(ele_vol);
      }
      endOfStave.max_length = *max_element(
          total_lengths.begin(), total_lengths.end()); // Calculate max. length for stave mother volume size calculation
      m.endOfStaves.push_back(endOfStave);
    }

    // Sensor
    xml_coll_t c_sensor(x_mod, _U(sensor));
    int iSensor = 0;
    m.sensor_offset = xml_comp_t(c_sensor).offset(0);
    m.sensor_material = theDetector.material(xml_comp_t(c_sensor).materialStr());
    m.sensor_thickness = xml_comp_t(c_sensor).thickness();
    m.sensor_z_offset = xml_comp_t(c_sensor).z_offset(0);
    m.sensor_name = xml_comp_t(c_sensor).nameStr("sensor");
    m.nGroupingModules =
        getAttrOrDefault(xml_comp_t(c_sensor), _Unicode(nGroupingModules),
                         int(1)); // Number of modules that are together using the same module id, but different sensor
                                  // ids (to more efficiently use GlobalTrackerReadoutID bits)

    // Try to load sensor components from external include file first
    bool use_include = false;
    dd4hep::xml::Handle_t component_source;
    std::unique_ptr<dd4hep::xml::DocumentHolder> doc;
    try {
      xml_coll_t incl(c_sensor, _U(include));
      if (incl) {
        doc = std::make_unique<dd4hep::xml::DocumentHolder>(
            dd4hep::xml::DocumentHandler().load(incl, incl.attr_value(_U(ref))));
        printout(DEBUG, det_name,
                 "Using sensor description from external file: " + _toString(incl.attr_value(_U(ref))));
        component_source = doc->root();
        use_include = true;
      }
    } catch (...) {
      printout(DEBUG, det_name, "No sensor description from external file found, using inline description instead");
      use_include = false;
    }

    // Either use external include file or inline sensor description
    xml_coll_t c_component =
        use_include ? xml_coll_t(component_source, _U(component)) : xml_coll_t(c_sensor, _U(component));

    for (c_component.reset(); c_component; ++c_component) {
      xml_comp_t component = c_component;
      double sensitive_thickness = getAttrOrDefault(component, _Unicode(thickness),
                                                    m.sensor_thickness); // Take the overall sensor thickness as default

      double sensor_insensitive_thickness_below = getAttrOrDefault(
          component, _Unicode(sensor_insensitive_thickness_below),
          0.); // Thickness of insensitive material in sensor before the sensitive material (i.e. closer to IP)
      double sensor_insensitive_thickness_above = getAttrOrDefault(
          component, _Unicode(sensor_insensitive_thickness_above),
          0.); // Thickness of insensitive material in sensor after the sensitive material (i.e. farther from IP)

      vector<double> thicknesses_split = {sensor_insensitive_thickness_below, sensitive_thickness,
                                          sensor_insensitive_thickness_above};
      vector<double> innerInsensitiveThickness_split = {
          0.,
          getAttrOrDefault(component, _Unicode(other_insensitive_thickness_below), 0.) +
              sensor_insensitive_thickness_below,
          0.}; // Thickness of insensitive material in front of sensitive volume (within sensor and e.g. from supports
               // before). Only the sensitive volume has this property
      vector<double> outerInsensitiveThickness_split = {
          0.,
          getAttrOrDefault(component, _Unicode(other_insensitive_thickness_above), 0.) +
              sensor_insensitive_thickness_above,
          0.}; // Thickness of insensitive material behind sensitive volume (within sensor and e.g. from supports
               // after). Only the sensitive volume has this property

      vector<string> sensor_part_names = {component.nameStr("sensor") + _toString(iSensor, "_insensitive_below_%d"),
                                          component.nameStr("sensor") + _toString(iSensor, "_%d"),
                                          component.nameStr("sensor") + _toString(iSensor, "_insensitive_above_%d")};
      vector<bool> isSensitive_split = {false, component.isSensitive(), false};
      m.nSensitivePerModule +=
          component.isSensitive() ? 1 : 0; // Count how many sensitive components there are per module

      vector<double> z_offsets = {
          m.sensor_z_offset + component.z_offset(0), m.sensor_z_offset + component.z_offset(0) + thicknesses_split[0],
          m.sensor_z_offset + component.z_offset(0) + thicknesses_split[0] + thicknesses_split[1]};

      for (int i = 0; i < int(thicknesses_split.size());
           i++) { // Loop over sensitive and insensitive parts of sensor, but skip parts with zero thickness
        if (thicknesses_split[i] == 0.)
          continue; // Skip components with zero thickness

        m.sensor_thicknesses.push_back(thicknesses_split[i]);
        m.insensitive_thicknesses_below.push_back(innerInsensitiveThickness_split[i]);
        m.insensitive_thicknesses_above.push_back(outerInsensitiveThickness_split[i]);
        m.sensor_sensitives.push_back(isSensitive_split[i]);
        m.sensor_xmin.push_back(component.xmin());
        m.sensor_xmax.push_back(component.xmax());
        m.sensor_ymin.push_back(component.ymin());
        m.sensor_ymax.push_back(component.ymax());
        m.sensor_names.push_back(sensor_part_names[i]);
        m.sensor_z_offsets.push_back(z_offsets[i]);

        Box ele_box = Box(abs(component.xmax() - component.xmin()) / 2., abs(component.ymax() - component.ymin()) / 2.,
                          m.sensor_thicknesses.back() / 2.);
        Volume ele_vol = Volume(m.sensor_names.back() + _toString(iSensor, "_%d"), ele_box, m.sensor_material);
        ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.visStr());

        if (m.sensor_sensitives.back())
          ele_vol.setSensitiveDetector(sens);
        m.sensor_volumes.push_back(ele_vol);
        iSensor++;
      }
    }
    m.sensor_width = *max_element(m.sensor_xmax.begin(), m.sensor_xmax.end()) -
                     *min_element(m.sensor_xmin.begin(), m.sensor_xmin.end());
    m.sensor_length = *max_element(m.sensor_ymax.begin(), m.sensor_ymax.end()) -
                      *min_element(m.sensor_ymin.begin(), m.sensor_ymin.end());
    printout(DEBUG, det_name,
             "Module: " + m.name + ", sensor width: " + to_string(m.sensor_width) +
                 ", sensor length: " + to_string(m.sensor_length));
    module_information_list.push_back(m);
  }
  // Collect disk supports
  // <support name z rmin rmax gap step> with <slice thickness material vis/> children.
  // Each slice is two half-disks ("Ds"): a top D and a bottom D. The disk is cut along the line
  //     y = +step for x < 0   and   y = -step for x > 0,
  // which jumps from +step to -step at x = 0, inside the hole. With step = 0 the cut is the
  // straight line y = 0; with step = half a line pitch the cut runs between two lines of
  // strings even when a line of strings sits on y = 0. The two Ds are then pulled apart along y,
  // by gap/2 each, which opens a gap of width "gap" along the cut.
  // The bottom D is the top D turned by 180 degrees around z
  struct support_slice {
    double z_centre;
    double thickness;
    Volume top, bottom;
  };
  struct support_information {
    string name;
    double gap; // the top D is placed gap/2 above its nominal position, the bottom D gap/2 below
    vector<support_slice> slices;
  };
  vector<support_information> supports;
  for (xml_coll_t si(x_det, _U(support)); si; ++si) {
    xml_comp_t x_sup = si;
    support_information s;
    s.name = x_sup.nameStr("support");
    double gap = getAttrOrDefault(x_sup, _Unicode(gap), 0.0);
    double step = getAttrOrDefault(x_sup, _Unicode(step), 0.0);
    double rmin = x_sup.rmin();
    double rmax = x_sup.rmax();
    if (step >= rmin)
      throw runtime_error(det_name + ": support " + s.name + ": the step of the cut must stay inside the hole");
    s.gap = gap;

    // Outline of the top D in (x, y), clockwise, as one polygon, before the Ds are pulled apart. Its lower edge is the cut line: y_right for
    // x > 0 and y_left for x < 0; the step between the two is inside the hole, so the outline is:
    // cut line on the right, outer arc, cut line on the left, then the edge of the hole back to the
    // start. The arcs are polygons with their vertices on the circles and a sagitta of at most
    // arc_tolerance. The gap is made when placing: the top D goes up by gap/2, the bottom D down.
    double y_left = +step;  // lower edge of the top D for x < 0
    double y_right = -step; // lower edge of the top D for x > 0
    const double arc_tolerance = 0.05 * dd4hep::mm;
    vector<double> px, py;
    auto add_arc = [&](double r, double phi_from, double phi_to) { // both ends included
      double max_dphi = 2. * acos(1. - arc_tolerance / r);
      int n = max(1, int(ceil(fabs(phi_to - phi_from) / max_dphi)));
      for (int i = 0; i <= n; ++i) {
        double phi = phi_from + (phi_to - phi_from) * i / n;
        px.push_back(r * cos(phi));
        py.push_back(r * sin(phi));
      }
    };
    add_arc(rmax, asin(y_right / rmax), M_PI - asin(y_left / rmax)); // outer edge, right to left
    add_arc(rmin, M_PI - asin(y_left / rmin), asin(y_right / rmin)); // hole, left to right
    // TGeoXtru convention: vertices clockwise. Viewers (JSROOT) take the orientation of the side
    // faces from the vertex order: anticlockwise, the side walls face inwards and are not drawn.
    reverse(px.begin(), px.end());
    reverse(py.begin(), py.end());

    double z_slice = x_sup.z();
    int iSlice = 0;
    for (xml_coll_t li(x_sup, _U(slice)); li; ++li, ++iSlice) {
      xml_comp_t x_slice = li;
      support_slice sl;
      sl.thickness = x_slice.thickness();
      sl.z_centre = z_slice + sl.thickness / 2.;
      Material mat = theDetector.material(x_slice.materialStr());
      string slice_name = s.name + _toString(iSlice, "_slice%d");
      double h = sl.thickness / 2.;
      ExtrudedPolygon top_shape(px, py, {-h, +h}, {0., 0.}, {0., 0.}, {1., 1.});
      sl.top = Volume(slice_name + "_top", top_shape, mat);
      sl.top.setVisAttributes(theDetector, x_slice.visStr());
      // Same shape, own volume, so that the bottom D carries its own name in the geometry tree
      sl.bottom = Volume(slice_name + "_bottom", top_shape, mat);
      sl.bottom.setVisAttributes(theDetector, x_slice.visStr());
      s.slices.push_back(sl);
      z_slice += sl.thickness;
    }
    supports.push_back(s);
  }

  vector<int> sides = {1};
  if (reflect) {
    sides.push_back(-1);
  }

  double endOfStave_max_length = 0.0;
  for (const auto& m : module_information_list) {
    for (const auto& endOfStave : m.endOfStaves) {
      endOfStave_max_length = std::max(endOfStave_max_length, endOfStave.max_length);
    }
  }

  printout(INFO, det_name, "Building of detector ...");
  int nLayers = 0;
  for (auto& side : sides) {
    string side_name = _toString(side, "side%d");

    Assembly side_assembly(side_name);
    pv = envelope.placeVolume(side_assembly);
    pv.addPhysVolID("side", side);

    DetElement sideDE(sdet, side_name, side);
    sideDE.setPlacement(pv);
    // Place disk supports
    for (const auto& sup : supports) {
      for (const auto& sl : sup.slices) {
        // Pull the Ds apart by the gap. The strings of each D are moved by the same amount in the
        // compact file (stave r = y +- OTEnd_D_gap / 2), so they stay on their D.
        Position top_centre(0., +sup.gap / 2., side * sl.z_centre);
        Position bottom_centre(0., -sup.gap / 2., side * sl.z_centre);
        side_assembly.placeVolume(sl.top, top_centre);                                               // top D
        side_assembly.placeVolume(sl.bottom, Transform3D(RotationZYX(M_PI, 0., 0.), bottom_centre)); // bottom D
      }
    }

    for (xml_coll_t li(x_det, _U(layer)); li; ++li) {
      xml_comp_t x_layer(li);

      if (x_layer.attr<bool>(_Unicode(ignore), false))
        continue; // Skip layers marked to be ignored. This can be used for example to easily switch
                  // off layers that are outside the envelopes of the detector
      else
        nLayers++;

      int layer_id = x_layer.id();
      double rmin = getAttrOrDefault(x_layer, _Unicode(rmin), 0.0);
      double rmax = getAttrOrDefault(x_layer, _Unicode(rmax), 0.);
      double dr = x_layer.dr(0);
      double z = x_layer.z();
      double layer_dz = x_layer.dz(0);
      int nPetals = x_layer.attr<int>(
          _Unicode(nphi), 1); // If no nphi is given for the layer, one does not build petals but instead looks for the
                              // nphi attribute within the stave, creating a ring-like structure
      double phiTot = x_layer.attr<double>(_Unicode(phiTot), 2. * M_PI); // Option to not use full 2*Pi for a layer
      double phi0_layer = x_layer.phi0(0);
      double reflect_rot = x_layer.attr<double>(_Unicode(reflect_rot), 0.0);

      string disk_name = _toString(layer_id, "layer%d");

      // Either use assembly or volume, depending on whether motherVolThickness is given
      PlacedVolume whole_disk_volume_placed;
      Volume whole_disk_volume_v;
      Assembly whole_disk_volume_a;
      double disk_motherVolThickness = getAttrOrDefault(x_layer, _Unicode(motherVolThickness), double(0.0));
      if (disk_motherVolThickness > 0.0) {
        Tube whole_disk_tube = Tube(rmin, rmax, disk_motherVolThickness / 2.);
        whole_disk_volume_v = Volume(disk_name, whole_disk_tube, theDetector.material("Air"));
        whole_disk_volume_v.setVisAttributes(theDetector, x_layer.visStr());
        whole_disk_volume_placed = side_assembly.placeVolume(
            whole_disk_volume_v, Position(0.0, 0.0, (z + disk_motherVolThickness / 2.) * side));
      } else {
        //// Use just assembly to avoid overlap between disk volume and other volumes
        whole_disk_volume_a = Assembly(disk_name);
        whole_disk_volume_placed = side_assembly.placeVolume(whole_disk_volume_a, Position(0.0, 0.0, z * side));
      }

      whole_disk_volume_placed.addPhysVolID("layer", layer_id);

      DetElement diskDE(sideDE, disk_name, layer_id);
      diskDE.setPlacement(whole_disk_volume_placed);

      int iModule_tot = 0;
      for (int iPetal = 0; iPetal < nPetals; iPetal++) {
        string petal_name = _toString(iPetal, "petal%d");
        Assembly petal_assembly(petal_name);
        if (disk_motherVolThickness > 0.)
          pv = whole_disk_volume_v.placeVolume(petal_assembly, Position(0., 0., -disk_motherVolThickness / 2. * side));
        else
          pv = whole_disk_volume_a.placeVolume(petal_assembly);

        int iStave = 0;
        for (xml_coll_t ri(x_layer, _U(stave)); ri; ++ri, ++iStave) { // Loop over all kinds of staves within one layer
          xml_comp_t x_stave = ri;

          int nmodules = x_stave.nmodules();
          double r_stave = x_stave.r();
          double z_offset = x_stave.z_offset(0);
          double stave_dz = x_stave.dz(0);
          double step = x_stave.step(); // Spacing of modules
          string moduleStr = x_stave.moduleStr();
          double phi0_stave = x_stave.phi0(0);
          double stave_offset = x_stave.offset(0);               // Offset of stave in r-phi
          int stave_nphi = x_stave.attr<int>(_Unicode(nphi), 1); // To create a ring-like structure within a layer
          bool stave_ignore = x_stave.attr<bool>(_Unicode(ignore), false);
          if (stave_ignore)
            continue; // Skip staves marked to be ignored. This can be used for example to easily switch
                      // off staves that are outside the envelopes of the detector

          assert(!(stave_nphi > 1 && nPetals > 1)); // nPetals > 1 and stave_nphi > 1 cannot be used simultaneously

          for (int stave_nphi_i = 0; stave_nphi_i < stave_nphi; stave_nphi_i++) {
            double phi = phiTot / nPetals * iPetal + phiTot / stave_nphi * stave_nphi_i + phi0_layer + phi0_stave +
                         (side == -1 ? reflect_rot : 0.0);
            double z_alternate = ((iPetal + stave_nphi_i) % 2 == 0)
                                     ? 0.0
                                     : layer_dz; // Have every second petal (nPetals > 1) or stave (stave_nphi > 1)
                                                 // shifted in z to create a staggered structure in z

            // Use the correct module
            auto m = *find_if(module_information_list.cbegin(), module_information_list.cend(),
                              [&moduleStr](const module_information& module) { return module.name == moduleStr; });

            // Place all components
            RotationZYX rot(phi, 0, 0);
            double stave_length = nmodules * m.sensor_length + (nmodules - 1) * step;
            double r = r_stave + ((iPetal % 2 == 0) ? 0.0 : dr);  // Position of the stave centre

            double x_pos = r * cos(phi) - stave_offset * sin(phi);
            double y_pos = r * sin(phi) + stave_offset * cos(phi);
            double z_pos = z_alternate + z_offset;
            if (side == -1) {
              z_pos = -z_pos;
            }
            Position stave_pos = Position(x_pos, y_pos, z_pos);

            string stave_name = petal_name + _toString(iStave, "_stave%d");

            PlacedVolume whole_stave_volume_placed;
            Volume whole_stave_volume_v;
            Assembly whole_stave_volume_a;
            double stave_motherVolThickness = getAttrOrDefault(x_stave, _Unicode(motherVolThickness), double(0.0));
            double stave_motherVolWidth = getAttrOrDefault(x_stave, _Unicode(motherVolWidth), double(0.0));
            if (stave_motherVolThickness > 0.0 && stave_motherVolWidth > 0.0) {
              Box whole_stave_box = Box(stave_motherVolWidth / 2., (stave_length + 2. * endOfStave_max_length) / 2.,
                                        stave_motherVolThickness / 2.);
              whole_stave_volume_v = Volume(stave_name, whole_stave_box, theDetector.material("Air"));
              whole_stave_volume_v.setVisAttributes(theDetector, x_stave.visStr(x_det.visStr()));
              whole_stave_volume_placed = petal_assembly.placeVolume(
                  whole_stave_volume_v,
                  Transform3D(rot, stave_pos + Position(0.0, 0.0, stave_motherVolThickness / 2. * side)));
            } else {
              //// Use just assembly to avoid overlap between stave volume and other volumes
              whole_stave_volume_a = Assembly(stave_name);
              whole_stave_volume_placed = petal_assembly.placeVolume(whole_stave_volume_a, Transform3D(rot, stave_pos));
            }

            // Place components
            for (auto& component : m.components_vec) {
              Assembly component_assembly(component.name);

              if (stave_motherVolThickness > 0.0 && stave_motherVolWidth > 0.0)
                pv = whole_stave_volume_v.placeVolume(component_assembly,
                                                      Position(0.0, 0.0, -stave_motherVolThickness / 2. * side));
              else
                pv = whole_stave_volume_a.placeVolume(component_assembly);

              for (int i = 0; i < int(component.thicknesses.size()); i++) {
                x_pos = component.offset + component.offsets[i];
                y_pos = 0.0;
                z_pos = component.z_offset + component.z_offsets[i] + component.thicknesses[i] / 2.;
                if (side == -1) {
                  z_pos = -z_pos;
                }
                Position pos(x_pos, y_pos, z_pos);

                // Volumes for stave elements cannot be defined for all staves together as they can have different
                // lengths
                if (component.isTube[i]) {
                  // Tube along the string (local y): built along z, then turned by 90 degrees around x
                  Tube ele_tube = Tube(component.inner_radii[i], component.outer_radii[i], stave_length / 2.);
                  Volume ele_vol = Volume(component.name + _toString(i, "_%d"), ele_tube, component.materials[i]);
                  ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.viss[i]);
                  pv = component_assembly.placeVolume(ele_vol, Transform3D(RotationX(M_PI / 2.), pos));
                } else {
                  Box ele_box = Box(component.widths[i] / 2., stave_length / 2., component.thicknesses[i] / 2.);
                  Volume ele_vol = Volume(component.name + _toString(i, "_%d"), ele_box, component.materials[i]);
                  ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.viss[i]);
                  pv = component_assembly.placeVolume(ele_vol, pos);
                }
              }
              component_assembly->GetShape()->ComputeBBox();
            }

            // Place end of stave structures
            int iEndOfStave = 0;
            for (auto& endOfStave : m.endOfStaves) {
              Assembly endOfStave_assembly(endOfStave.name + _toString(iEndOfStave, "_%d"));

              if (stave_motherVolThickness > 0.0 && stave_motherVolWidth > 0.0)
                pv = whole_stave_volume_v.placeVolume(endOfStave_assembly,
                                                      Position(0.0, 0.0, -stave_motherVolThickness / 2. * side));
              else
                pv = whole_stave_volume_a.placeVolume(endOfStave_assembly);

              for (int i = 0; i < int(endOfStave.thicknesses.size()); i++) {
                x_pos = endOfStave.offset + endOfStave.offsets[i];
                y_pos = endOfStave.xs[i] > 0 ? stave_length / 2. + endOfStave.lengths[i] / 2. + endOfStave.dxs[i]
                                             : -(stave_length / 2. + endOfStave.lengths[i] / 2. + endOfStave.dxs[i]);
                z_pos = endOfStave.z_offset + endOfStave.z_offsets[i] + endOfStave.thicknesses[i] / 2.;

                if (side == -1) {
                  z_pos = -z_pos;
                }
                Position pos(x_pos, y_pos, z_pos);

                pv = endOfStave_assembly.placeVolume(endOfStave.volumes[i], pos);
                iEndOfStave++;
              }
              endOfStave_assembly->GetShape()->ComputeBBox();
            }

            // Place sensor
            for (int iModule = 0; iModule < nmodules; iModule++) {
              int iModule_VolID =
                  int(iModule_tot / m.nGroupingModules); // To more efficiently use GlobalTrackerReadoutID bits, use the
                                                         // same module id for every nGroupingModules modules and
                                                         // distinguish them by the sensor id instead
              string module_name = stave_name + "_" + m.sensor_name + _toString(iModule_tot, "_module%d");
              Assembly module_assembly(module_name);

              if (stave_motherVolThickness > 0.0 && stave_motherVolWidth > 0.0)
                pv = whole_stave_volume_v.placeVolume(module_assembly,
                                                      Position(0.0, 0.0, -stave_motherVolThickness / 2. * side));
              else
                pv = whole_stave_volume_a.placeVolume(module_assembly);

              pv.addPhysVolID("module", iModule_VolID);
              DetElement moduleDE(diskDE, module_name, iModule_tot);
              moduleDE.setPlacement(pv);

              int iSensitive = iModule_tot % m.nGroupingModules *
                               m.nSensitivePerModule; // To more efficiently use GlobalTrackerReadoutID bits, use the
                                                      // same module id for every nGroupingModules modules and
                                                      // distinguish them by the sensor id instead
              for (int i = 0; i < int(m.sensor_volumes.size()); i++) {
                double z_alternate_module = (iModule % 2 == 0) ? 0.0 : stave_dz;
                x_pos = m.sensor_offset;
                y_pos = -stave_length / 2. + m.sensor_length / 2. + iModule * m.sensor_length + iModule * step;
                z_pos = m.sensor_z_offsets[i] + z_alternate_module + m.sensor_thicknesses[i] / 2.;
                if (side == -1) {
                  z_pos = -z_pos;
                }
                Position pos(x_pos, y_pos, z_pos);

                x_pos = m.sensor_xmin[i] + abs(m.sensor_xmax[i] - m.sensor_xmin[i]) / 2.;
                y_pos = m.sensor_ymin[i] + abs(m.sensor_ymax[i] - m.sensor_ymin[i]) / 2.;
                z_pos = 0;
                Position pos_i(x_pos, y_pos, z_pos);

                // Place active sensor parts
                if (m.sensor_sensitives[i]) {
                  string sensor_name = module_name + _toString(iSensitive, "_sensor%d");
                  pv = module_assembly.placeVolume(m.sensor_volumes[i], pos + pos_i);

                  pv.addPhysVolID("sensor", iSensitive);
                  DetElement sensorDE(moduleDE, sensor_name, iSensitive);
                  sensorDE.setPlacement(pv);
                  iSensitive++;
                }
                // Place passive sensor parts
                else {
                  pv = module_assembly.placeVolume(m.sensor_volumes[i], pos + pos_i);
                }
              }
              iModule_tot++;
              module_assembly->GetShape()->ComputeBBox();
            }
            if (stave_motherVolThickness > 0.0 && stave_motherVolWidth > 0.0) {
            } else {
              whole_stave_volume_a->GetShape()->ComputeBBox();
            }
          }
        }
        petal_assembly->GetShape()->ComputeBBox();
      }
      if (disk_motherVolThickness > 0.0) {
      } else {
        whole_disk_volume_a->GetShape()->ComputeBBox();
      }
    }
    side_assembly->GetShape()->ComputeBBox();
  }

  if (nLayers > 0) {
    sdet.setAttributes(theDetector, envelope, x_det.regionStr(), x_det.limitsStr(), x_det.visStr());
    pv.addPhysVolID("system", x_det.id());
  } else {
    printout(WARNING, det_name,
             "No layer found for this detector. Did you ignore all layers using 'ignore' in layer definition?");
  }

  printout(INFO, det_name, "Building of detector successfully completed");

  return sdet;
}

DECLARE_DETELEMENT(OuterTrackerEndcap_detailed_o1_v01, create_detector)

// The last part of the module: which plot draws what Python sends.

const KINDS = {
  map: mount(MapPlot),
  tree: mount(TreePlot),
  bins: mount(BinsPlot),
  traces: mount(TracesPlot),
};

export default (component) => KINDS[component.data.kind](component);

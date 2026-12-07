// Polygons are drawn once a view is this narrow (µm), when cells can be told
// apart; wider, they would be a blur of outlines. The default of the
// "Shapes shown up to" setting; kept apart from the layer so the stores can
// read it without pulling the layer in.
export const SHAPES_SHOW_WIDTH = 2000;

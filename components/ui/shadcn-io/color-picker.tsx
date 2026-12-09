"use client";

import Color from "color";
import { Pipette } from "lucide-react";
import {
  createContext,
  type HTMLAttributes,
  useCallback,
  useContext,
  useEffect,
  useMemo,
  useRef,
  useState,
} from "react";
import { Button } from "@heroui/button";
import { Input } from "@heroui/input";
import { Slider } from "@heroui/react";
import { Select, SelectItem } from "@heroui/select";

import { cn } from "@/lib/utils";
import { parseHex } from "@/lib/utils/hex-color";

interface ColorPickerContextValue {
  hue: number;
  saturation: number;
  lightness: number;
  alpha: number;
  mode: string;
  setHue: (hue: number) => void;
  setSaturation: (saturation: number) => void;
  setLightness: (lightness: number) => void;
  setAlpha: (alpha: number) => void;
  setMode: (mode: string) => void;
}

const ColorPickerContext = createContext<ColorPickerContextValue | undefined>(
  undefined,
);

export const useColorPicker = () => {
  const context = useContext(ColorPickerContext);

  if (!context) {
    throw new Error("useColorPicker must be used within a ColorPickerProvider");
  }

  return context;
};

export type ColorPickerProps = Omit<
  HTMLAttributes<HTMLDivElement>,
  "onChange"
> & {
  value?: Parameters<typeof Color>[0];
  defaultValue?: Parameters<typeof Color>[0];
  onChange?: (value: string) => void;
};

export const ColorPicker = ({
  value,
  defaultValue = "#000000",
  onChange,
  className,
  children,
  ...props
}: ColorPickerProps) => {
  const initialColor = value ? Color(value) : Color(defaultValue);

  const [hue, setHue] = useState(initialColor.hue());
  const [saturation, setSaturation] = useState(initialColor.saturationl());
  const [lightness, setLightness] = useState(initialColor.lightness());
  const [alpha, setAlpha] = useState(1.0); // Always 100% opacity
  const [mode, setMode] = useState("hsl");
  const onChangeRef = useRef(onChange);

  // Keep ref updated
  useEffect(() => {
    onChangeRef.current = onChange;
  }, [onChange]);

  // Call onChange when internal state changes (not on mount)
  const isFirstRender = useRef(true);

  useEffect(() => {
    if (isFirstRender.current) {
      isFirstRender.current = false;

      return;
    }

    const color = Color.hsl(hue, saturation, lightness);

    // Use hex() instead of hexa() to exclude alpha channel
    onChangeRef.current?.(color.hex());
  }, [hue, saturation, lightness]);

  const contextValue = useMemo<ColorPickerContextValue>(
    () => ({
      hue,
      saturation,
      lightness,
      alpha,
      mode,
      setHue,
      setSaturation,
      setLightness,
      setAlpha,
      setMode,
    }),
    [hue, saturation, lightness, alpha, mode],
  );

  return (
    <ColorPickerContext.Provider value={contextValue}>
      <div className={cn("space-y-3", className)} {...props}>
        {children}
      </div>
    </ColorPickerContext.Provider>
  );
};

export const ColorPickerSelection = () => {
  const { hue, saturation, lightness } = useColorPicker();
  const [pos, setPos] = useState({ x: saturation, y: 100 - lightness });
  const canvasRef = useRef<HTMLCanvasElement>(null);

  useEffect(() => {
    const canvas = canvasRef.current;

    if (!canvas) return;

    const ctx = canvas.getContext("2d");

    if (!ctx) return;

    // Draw saturation gradient (left to right)
    const saturationGradient = ctx.createLinearGradient(0, 0, canvas.width, 0);

    saturationGradient.addColorStop(0, `hsl(${hue}, 0%, 50%)`);
    saturationGradient.addColorStop(1, `hsl(${hue}, 100%, 50%)`);
    ctx.fillStyle = saturationGradient;
    ctx.fillRect(0, 0, canvas.width, canvas.height);

    // Draw lightness gradient (top to bottom)
    const lightnessGradient = ctx.createLinearGradient(0, 0, 0, canvas.height);

    lightnessGradient.addColorStop(0, "rgba(255, 255, 255, 1)");
    lightnessGradient.addColorStop(0.5, "rgba(255, 255, 255, 0)");
    lightnessGradient.addColorStop(0.5, "rgba(0, 0, 0, 0)");
    lightnessGradient.addColorStop(1, "rgba(0, 0, 0, 1)");
    ctx.fillStyle = lightnessGradient;
    ctx.fillRect(0, 0, canvas.width, canvas.height);
  }, [hue]);

  const { setSaturation, setLightness } = useColorPicker();

  const handleMove = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      const canvas = canvasRef.current;

      if (!canvas) return;

      const rect = canvas.getBoundingClientRect();
      const x = Math.max(0, Math.min(e.clientX - rect.left, rect.width));
      const y = Math.max(0, Math.min(e.clientY - rect.top, rect.height));

      const saturationValue = (x / rect.width) * 100;
      const lightnessValue = 100 - (y / rect.height) * 100;

      setPos({ x: saturationValue, y: 100 - lightnessValue });
      setSaturation(saturationValue);
      setLightness(lightnessValue);
    },
    [setSaturation, setLightness],
  );

  const handleMouseDown = (e: React.MouseEvent<HTMLCanvasElement>) => {
    handleMove(e);
    const handleMouseMove = (e: MouseEvent) => {
      handleMove(e as any);
    };
    const handleMouseUp = () => {
      document.removeEventListener("mousemove", handleMouseMove);
      document.removeEventListener("mouseup", handleMouseUp);
    };

    document.addEventListener("mousemove", handleMouseMove);
    document.addEventListener("mouseup", handleMouseUp);
  };

  return (
    <div className="relative h-48 w-full cursor-crosshair rounded-md overflow-hidden">
      <canvas
        ref={canvasRef}
        className="h-full w-full"
        height={192}
        width={300}
        onMouseDown={handleMouseDown}
      />
      <div
        className="absolute h-4 w-4 -translate-x-1/2 -translate-y-1/2 rounded-full border-2 border-white shadow-md pointer-events-none"
        style={{
          left: `${pos.x}%`,
          top: `${pos.y}%`,
        }}
      />
    </div>
  );
};

export const ColorPickerHue = () => {
  const { hue, setHue } = useColorPicker();

  return (
    <Slider
      aria-label="Hue"
      className="w-full"
      classNames={{
        base: "w-full",
        trackWrapper: "relative flex w-full gap-0 items-center",
        track:
          "h-3 rounded-full w-full overflow-hidden border border-white/20 !bg-transparent bg-[linear-gradient(90deg,_#ff0000,_#ffff00,_#00ff00,_#00ffff,_#0000ff,_#ff00ff,_#ff0000)]",
        filler: "hidden",
        thumb:
          "h-5 w-5 bg-white border-2 border-gray-300 absolute top-1/2 -translate-y-1/2",
      }}
      maxValue={360}
      minValue={0}
      renderThumb={(props) => (
        <div
          {...props}
          className="h-5 w-5 rounded-full bg-white border-2 border-gray-300 shadow-md"
        />
      )}
      value={hue}
      onChange={(value) => setHue(value as number)}
    />
  );
};

export const ColorPickerAlpha = () => {
  const { alpha, setAlpha } = useColorPicker();

  return (
    <Slider
      aria-label="Alpha"
      className="w-full"
      classNames={{
        track: "h-3 rounded-md",
        filler: "h-3 rounded-md",
        thumb: "h-5 w-5 bg-white border-2 border-gray-300",
      }}
      maxValue={100}
      minValue={0}
      step={1}
      value={alpha * 100}
      onChange={(value) => setAlpha((value as number) / 100)}
    />
  );
};

/**
 * The colour as hex, to copy — and to type or paste into: a whole hex
 * (`#rrggbb`, `rrggbb` or `#rgb`) takes effect as soon as it is one.
 */
export const ColorPickerOutput = () => {
  const { hue, saturation, lightness, setHue, setSaturation, setLightness } =
    useColorPicker();
  const hex = useMemo(
    () => Color.hsl(hue, saturation, lightness).hex(),
    [hue, saturation, lightness],
  );
  // What is being typed, until it is a colour or the field is left
  const [draft, setDraft] = useState<string | null>(null);

  return (
    <Input
      aria-label="Hex colour"
      classNames={{
        input: "text-xs font-mono",
      }}
      isInvalid={draft !== null && !parseHex(draft)}
      size="sm"
      spellCheck="false"
      value={draft ?? hex}
      onBlur={() => setDraft(null)}
      onFocus={(e) => (e.target as HTMLInputElement).select()}
      onValueChange={(text) => {
        const parsed = parseHex(text);

        setDraft(text);
        if (!parsed) return;
        const color = Color(parsed);

        setHue(color.hue());
        setSaturation(color.saturationl());
        setLightness(color.lightness());
      }}
    />
  );
};

export const ColorPickerFormat = () => {
  const { mode, setMode } = useColorPicker();

  return (
    <Select
      className="w-24"
      selectedKeys={[mode]}
      size="sm"
      onSelectionChange={(keys) => {
        const selected = Array.from(keys)[0];

        if (selected) setMode(selected.toString());
      }}
    >
      <SelectItem key="hsl">HSL</SelectItem>
      <SelectItem key="rgb">RGB</SelectItem>
      <SelectItem key="hex">HEX</SelectItem>
    </Select>
  );
};

export const ColorPickerEyeDropper = () => {
  const { setHue, setSaturation, setLightness, setAlpha } = useColorPicker();

  const handleEyeDropper = async () => {
    if (!("EyeDropper" in window)) {
      alert("EyeDropper API is not supported in your browser");

      return;
    }

    try {
      const eyeDropper = new (window as any).EyeDropper();
      const result = await eyeDropper.open();
      const color = Color(result.sRGBHex);

      setHue(color.hue());
      setSaturation(color.saturationl());
      setLightness(color.lightness());
      setAlpha(color.alpha());
    } catch (e) {
      // User cancelled
    }
  };

  return (
    <Button isIconOnly size="sm" variant="bordered" onPress={handleEyeDropper}>
      <Pipette className="h-4 w-4" />
    </Button>
  );
};
